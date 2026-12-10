#!/usr/bin/env python3
"""Print mean pairwise TMRCA across tree sequences in genomic windows."""

import argparse
import csv
import math
import sys
from functools import partial
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import tskit
import yaml


def parse_args():
    parser = argparse.ArgumentParser(
        description=(
            "Stream over .trees files and print the mean pairwise TMRCA "
            "for each genomic window."
        )
    )
    parser.add_argument(
        "trees",
        type=Path,
        help="A .trees file or a directory recursively containing .trees files.",
    )
    parser.add_argument(
        "--window-size",
        type=float,
        default=10_000.0,
        help="Window size in bp (default: 10000).",
    )
    parser.add_argument(
        "--progress-every",
        type=int,
        default=1_000,
        help="Report progress every N files on stderr; 0 disables it (default: 1000).",
    )
    parser.add_argument(
        "--cores",
        type=int,
        default=1,
        help="Number of worker processes (default: 1).",
    )
    parser.add_argument(
        "--arrangements-config",
        type=Path,
        help=(
            "Parameter YAML defining standard/inverted sample counts. When set, "
            "report ST-ST, INV-INV, and ST-INV means instead of the all-pairs mean."
        ),
    )
    parser.add_argument(
        "--plot",
        type=Path,
        help="Optionally write a PNG plot of the reported window means.",
    )
    parser.add_argument(
        "--mutation-rate",
        type=float,
        help=(
            "Optionally report expected pairwise diversity per bp, "
            "2 * mutation_rate * TMRCA, instead of TMRCA."
        ),
    )
    parser.add_argument(
        "--replicate-interval",
        nargs=2,
        type=float,
        metavar=("LOWER", "UPPER"),
        help=(
            "Shade these replicate quantiles around each mean curve, e.g. "
            "--replicate-interval 0.1 0.9. Values are retained in memory only "
            "when this option is used."
        ),
    )
    return parser.parse_args()


def tree_paths(path):
    if path.is_file():
        if path.suffix != ".trees":
            raise ValueError(f"Input file does not end in .trees: {path}")
        yield path
    elif path.is_dir():
        yield from path.rglob("*.trees")
    else:
        raise FileNotFoundError(f"Tree input does not exist: {path}")


def window_breaks(sequence_length, window_size):
    breaks = np.arange(0.0, sequence_length, window_size, dtype=np.float64)
    if len(breaks) == 0 or breaks[0] != 0.0:
        breaks = np.insert(breaks, 0, 0.0)
    if breaks[-1] != sequence_length:
        breaks = np.append(breaks, sequence_length)
    return breaks


def arrangement_groups(config_path):
    config = yaml.safe_load(config_path.read_text()) or {}
    demes = config.get("Demes")
    if not isinstance(demes, dict):
        raise ValueError(f"{config_path} does not contain a Demes mapping.")

    standard_ids = []
    inverted_ids = []
    next_sample = 0
    for population_config in demes.values():
        if not isinstance(population_config, dict):
            continue
        samples = population_config.get("samples")
        if samples is None:
            continue
        if not isinstance(samples, dict):
            raise ValueError("Each sampled deme must define samples as a mapping.")
        standard = int(samples.get("standard", 0))
        inverted = int(samples.get("inverted", 0))
        standard_ids.extend(range(next_sample, next_sample + standard))
        next_sample += standard
        inverted_ids.extend(range(next_sample, next_sample + inverted))
        next_sample += inverted

    if len(standard_ids) < 2 or len(inverted_ids) < 2:
        raise ValueError("Need at least two standard and two inverted samples.")
    return (
        np.asarray(standard_ids, dtype=np.int32),
        np.asarray(inverted_ids, dtype=np.int32),
        next_sample,
    )


def summarize_tree(path, window_size, arrangements=None):
    ts = tskit.load(str(path))
    samples = ts.samples()
    if len(samples) < 2:
        raise ValueError(f"{path} contains fewer than two samples.")
    if not np.allclose(ts.tables.nodes.time[samples], 0.0):
        raise ValueError(f"{path} contains samples that are not at time zero.")

    windows = window_breaks(float(ts.sequence_length), window_size)
    if arrangements is None:
        # For time-zero samples, branch diversity is the mean path length
        # between sample pairs, which equals twice their mean TMRCA.
        branch_diversity = np.asarray(
            ts.diversity(
                sample_sets=[samples],
                windows=windows,
                mode="branch",
                span_normalise=True,
            ),
            dtype=np.float64,
        )[:, 0]
        tmrca = branch_diversity[:, np.newaxis] / 2.0
    else:
        standard, inverted, expected_count = arrangements
        if len(samples) != expected_count or not np.array_equal(
            samples, np.arange(expected_count, dtype=samples.dtype)
        ):
            raise ValueError(
                f"{path} sample IDs do not match the ordering defined by the config."
            )
        within = np.asarray(
            ts.diversity(
                sample_sets=[standard, inverted],
                windows=windows,
                mode="branch",
                span_normalise=True,
            ),
            dtype=np.float64,
        ) / 2.0
        between = np.asarray(
            ts.divergence(
                sample_sets=[standard, inverted],
                indexes=[(0, 1)],
                windows=windows,
                mode="branch",
                span_normalise=True,
            ),
            dtype=np.float64,
        ) / 2.0
        tmrca = np.column_stack((within[:, 0], within[:, 1], between[:, 0]))
    if not np.all(np.isfinite(tmrca)):
        raise ValueError(f"{path} produced a non-finite TMRCA value.")
    return float(ts.sequence_length), len(samples), tmrca


def write_plot(
    path,
    windows,
    means,
    labels,
    file_count,
    expected_pi=False,
    lower=None,
    upper=None,
):
    y_label = (
        "Expected pairwise diversity per bp, pi"
        if expected_pi
        else "Mean pairwise TMRCA (generations)"
    )
    title_metric = "Expected pi" if expected_pi else "Mean pairwise TMRCA"
    if path.suffix.lower() == ".svg":
        width, height = 900, 520
        left, right, top, bottom = 92, 25, 55, 70
        plot_width = width - left - right
        plot_height = height - top - bottom
        positions = (windows[:-1] + windows[1:]) / 2.0e6
        x_min, x_max = float(positions[0]), float(positions[-1])
        y_min = float(np.min(means if lower is None else lower))
        y_max = float(np.max(means if upper is None else upper))
        y_pad = 0.05 * (y_max - y_min or 1.0)
        y_min -= y_pad
        y_max += y_pad

        def sx(value):
            return left + (value - x_min) / (x_max - x_min) * plot_width

        def sy(value):
            return top + (y_max - value) / (y_max - y_min) * plot_height

        colors = ("#4477AA", "#228833", "#CC6677")
        elements = [
            f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}">',
            '<rect width="100%" height="100%" fill="white"/>',
            '<style>text{font-family:Arial,sans-serif;fill:#222}.tick{font-size:13px}.label{font-size:16px}.title{font-size:19px;font-weight:600}</style>',
            f'<text class="title" x="{width / 2}" y="28" text-anchor="middle">{title_metric} by arrangement ({file_count:,} replicates)</text>',
        ]
        for tick in np.linspace(x_min, x_max, 6):
            x = sx(float(tick))
            elements.append(f'<line x1="{x:.2f}" y1="{top}" x2="{x:.2f}" y2="{top + plot_height}" stroke="#e6e6e6"/>')
            elements.append(f'<text class="tick" x="{x:.2f}" y="{top + plot_height + 23}" text-anchor="middle">{tick:.1f}</text>')
        for tick in np.linspace(y_min, y_max, 6):
            y = sy(float(tick))
            tick_label = f"{tick:.4f}" if expected_pi else f"{tick:,.0f}"
            elements.append(f'<line x1="{left}" y1="{y:.2f}" x2="{left + plot_width}" y2="{y:.2f}" stroke="#e6e6e6"/>')
            elements.append(f'<text class="tick" x="{left - 10}" y="{y + 4:.2f}" text-anchor="end">{tick_label}</text>')
        elements.extend(
            (
                f'<line x1="{left}" y1="{top + plot_height}" x2="{left + plot_width}" y2="{top + plot_height}" stroke="#333"/>',
                f'<line x1="{left}" y1="{top}" x2="{left}" y2="{top + plot_height}" stroke="#333"/>',
                f'<text class="label" x="{left + plot_width / 2}" y="{height - 16}" text-anchor="middle">Position in inversion (Mb)</text>',
                f'<text class="label" x="20" y="{top + plot_height / 2}" text-anchor="middle" transform="rotate(-90 20 {top + plot_height / 2})">{y_label}</text>',
            )
        )
        for index, label in enumerate(labels):
            color = colors[index % len(colors)]
            if lower is not None and upper is not None:
                upper_points = [
                    (sx(float(x)), sy(float(y)))
                    for x, y in zip(positions, upper[:, index])
                ]
                lower_points = [
                    (sx(float(x)), sy(float(y)))
                    for x, y in zip(positions[::-1], lower[::-1, index])
                ]
                interval_points = " ".join(
                    f"{x:.2f},{y:.2f}" for x, y in upper_points + lower_points
                )
                elements.append(
                    f'<polygon points="{interval_points}" fill="{color}" '
                    'fill-opacity="0.16" stroke="none"/>'
                )
            points = " ".join(
                f"{sx(float(x)):.2f},{sy(float(y)):.2f}"
                for x, y in zip(positions, means[:, index])
            )
            elements.append(f'<polyline points="{points}" fill="none" stroke="{color}" stroke-width="2.5"/>')
            legend_x = left + plot_width - 145
            legend_y = top + 18 + index * 24
            elements.append(f'<line x1="{legend_x}" y1="{legend_y}" x2="{legend_x + 28}" y2="{legend_y}" stroke="{color}" stroke-width="3"/>')
            elements.append(f'<text class="tick" x="{legend_x + 36}" y="{legend_y + 4}">{label}</text>')
        elements.append("</svg>")
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text("\n".join(elements))
        return

    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    positions_mb = (windows[:-1] + windows[1:]) / 2.0e6
    colors = ("#4477AA", "#228833", "#CC6677")
    fig, ax = plt.subplots(figsize=(8.6, 5.0))
    for index, label in enumerate(labels):
        if lower is not None and upper is not None:
            ax.fill_between(
                positions_mb,
                lower[:, index],
                upper[:, index],
                color=colors[index % len(colors)],
                alpha=0.16,
                linewidth=0,
            )
        ax.plot(
            positions_mb,
            means[:, index],
            color=colors[index % len(colors)],
            linewidth=2.0,
            label=label,
        )
    ax.set_xlabel("Position in inversion (Mb)")
    ax.set_ylabel(y_label)
    ax.set_title(f"{title_metric} by arrangement ({file_count:,} replicates)")
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend(frameon=False)
    fig.tight_layout()
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=220, bbox_inches="tight")
    plt.close(fig)


def parallel_map(function, values, workers):
    if workers == 1:
        yield from map(function, values)
        return

    # Each file is an independent replicate. Processes avoid Python's GIL,
    # while imap streams results instead of retaining every replicate array.
    with Pool(processes=workers) as pool:
        yield from pool.imap(function, values, chunksize=1)


def main():
    args = parse_args()
    if not math.isfinite(args.window_size) or args.window_size <= 0.0:
        raise ValueError("--window-size must be positive and finite.")
    if args.progress_every < 0:
        raise ValueError("--progress-every must be nonnegative.")
    if args.cores <= 0:
        raise ValueError("--cores must be positive.")
    if args.mutation_rate is not None and (
        not math.isfinite(args.mutation_rate) or args.mutation_rate < 0.0
    ):
        raise ValueError("--mutation-rate must be nonnegative and finite.")
    if args.replicate_interval is not None:
        lower_q, upper_q = args.replicate_interval
        if not (0.0 <= lower_q < upper_q <= 1.0):
            raise ValueError(
                "--replicate-interval must satisfy 0 <= LOWER < UPPER <= 1."
            )

    windows = None
    tmrca_sum = None
    expected_samples = None
    file_count = 0
    replicate_values = [] if args.replicate_interval is not None else None

    arrangements = None
    labels = ["All pairs"]
    if args.arrangements_config is not None:
        arrangements = arrangement_groups(args.arrangements_config)
        labels = ["ST-ST", "INV-INV", "ST-INV"]

    summarize = partial(
        summarize_tree,
        window_size=args.window_size,
        arrangements=arrangements,
    )
    results = parallel_map(summarize, tree_paths(args.trees), args.cores)
    for sequence_length, sample_count, tmrca in results:
        if windows is None:
            windows = window_breaks(sequence_length, args.window_size)
            tmrca_sum = np.zeros_like(tmrca, dtype=np.float64)
            expected_samples = sample_count
        elif not math.isclose(
            sequence_length, windows[-1], rel_tol=1e-12, abs_tol=1e-6
        ):
            raise ValueError(
                f"A tree sequence has length {sequence_length}; expected {windows[-1]}."
            )
        elif sample_count != expected_samples:
            raise ValueError(
                f"A tree sequence contains {sample_count} samples; "
                f"expected {expected_samples}."
            )

        tmrca_sum += tmrca
        if replicate_values is not None:
            replicate_values.append(tmrca)
        file_count += 1
        if args.progress_every and file_count % args.progress_every == 0:
            print(f"Processed {file_count} tree files", file=sys.stderr, flush=True)

    if file_count == 0:
        raise ValueError(f"No .trees files found under {args.trees}.")

    mean_tmrca = tmrca_sum / file_count
    reported_values = mean_tmrca
    interval_lower = None
    interval_upper = None
    if replicate_values is not None:
        lower_q, upper_q = args.replicate_interval
        stacked = np.stack(replicate_values)
        interval_lower, interval_upper = np.quantile(
            stacked,
            [lower_q, upper_q],
            axis=0,
        )
    if args.mutation_rate is not None:
        reported_values = 2.0 * args.mutation_rate * mean_tmrca
        if interval_lower is not None:
            interval_lower = 2.0 * args.mutation_rate * interval_lower
            interval_upper = 2.0 * args.mutation_rate * interval_upper
    writer = csv.writer(sys.stdout)
    if args.mutation_rate is None:
        value_columns = [
            "mean_pairwise_tmrca_generations"
            if label == "All pairs"
            else f"mean_tmrca_{label.lower().replace('-', '_')}_generations"
            for label in labels
        ]
    else:
        value_columns = [
            f"expected_pi_{label.lower().replace('-', '_')}_per_bp"
            for label in labels
        ]
    writer.writerow(["window_left_bp", "window_right_bp", *value_columns, "replicates"])
    for window_index, (left, right) in enumerate(zip(windows[:-1], windows[1:])):
        writer.writerow(
            [
                f"{left:.10g}",
                f"{right:.10g}",
                *(f"{value:.12g}" for value in reported_values[window_index]),
                file_count,
            ]
        )

    if args.plot is not None:
        write_plot(
            args.plot,
            windows,
            reported_values,
            labels,
            file_count,
            expected_pi=args.mutation_rate is not None,
            lower=interval_lower,
            upper=interval_upper,
        )

    print(
        f"Summarized {file_count} tree files into {len(mean_tmrca)} windows.",
        file=sys.stderr,
    )


if __name__ == "__main__":
    main()
