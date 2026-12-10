#!/usr/bin/env python3
"""Summarize arrangement-specific pairwise TMRCA within each population."""

import argparse
import csv
import math
import re
import sys
from functools import partial
from pathlib import Path

import numpy as np
import tskit
import yaml

from mean_tmrca_windows import parallel_map, tree_paths, window_breaks


PAIR_LABELS = ("ST-ST", "INV-INV", "ST-INV")
COLORS = ("#4477AA", "#228833", "#CC6677")


def parse_args():
    parser = argparse.ArgumentParser(
        description=(
            "Report arrangement-specific pairwise TMRCA separately within each "
            "sampled population."
        )
    )
    parser.add_argument(
        "trees",
        type=Path,
        help="A .trees file or directory recursively containing .trees files.",
    )
    parser.add_argument(
        "--arrangements-config",
        type=Path,
        required=True,
        help="Parameter YAML defining each population's ST and INV sample counts.",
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
        "--plot",
        type=Path,
        help="Optionally write a two-panel PNG or SVG plot.",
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
            "--replicate-interval 0.1 0.9."
        ),
    )
    return parser.parse_args()


def population_arrangement_groups(config_path):
    config = yaml.safe_load(config_path.read_text()) or {}
    demes = config.get("Demes")
    if not isinstance(demes, dict):
        raise ValueError(f"{config_path} does not contain a Demes mapping.")

    groups = []
    next_sample = 0
    for population_name, population_config in demes.items():
        if not isinstance(population_config, dict):
            continue
        samples = population_config.get("samples")
        if samples is None:
            continue
        if not isinstance(samples, dict):
            raise ValueError(
                f"Demes.{population_name}.samples must be a mapping."
            )

        standard_count = int(samples.get("standard", 0))
        inverted_count = int(samples.get("inverted", 0))
        if standard_count < 2 or inverted_count < 2:
            raise ValueError(
                f"Population {population_name} needs at least two standard and "
                "two inverted samples."
            )

        standard = np.arange(
            next_sample,
            next_sample + standard_count,
            dtype=np.int32,
        )
        next_sample += standard_count
        inverted = np.arange(
            next_sample,
            next_sample + inverted_count,
            dtype=np.int32,
        )
        next_sample += inverted_count
        groups.append((str(population_name), standard, inverted))

    if not groups:
        raise ValueError("No sampled populations were found in the parameter YAML.")
    return groups, next_sample


def summarize_tree(path, window_size, population_groups, expected_count):
    ts = tskit.load(str(path))
    samples = ts.samples()
    if len(samples) != expected_count or not np.array_equal(
        samples,
        np.arange(expected_count, dtype=samples.dtype),
    ):
        raise ValueError(
            f"{path} sample IDs do not match the ordering defined by the config."
        )
    if not np.allclose(ts.tables.nodes.time[samples], 0.0):
        raise ValueError(f"{path} contains samples that are not at time zero.")

    # The YAML defines arrangement through deterministic sample order. The tree
    # sequence independently stores population on each sample node; require the
    # two sources to agree before calculating a population-specific statistic.
    sample_populations = ts.tables.nodes.population[samples]
    observed_population_ids = set()
    sample_sets = []
    for population_name, standard, inverted in population_groups:
        population_ids = np.unique(
            sample_populations[np.concatenate((standard, inverted))]
        )
        if len(population_ids) != 1 or population_ids[0] == tskit.NULL:
            raise ValueError(
                f"{path} samples assigned to {population_name} do not share one "
                "stored population ID."
            )
        population_id = int(population_ids[0])
        if population_id in observed_population_ids:
            raise ValueError(
                f"{path} maps multiple configured populations to stored "
                f"population {population_id}."
            )
        observed_population_ids.add(population_id)
        sample_sets.extend((standard, inverted))

    windows = window_breaks(float(ts.sequence_length), window_size)
    within = np.asarray(
        ts.diversity(
            sample_sets=sample_sets,
            windows=windows,
            mode="branch",
            span_normalise=True,
        ),
        dtype=np.float64,
    ) / 2.0
    between = np.asarray(
        ts.divergence(
            sample_sets=sample_sets,
            indexes=[(2 * index, 2 * index + 1) for index in range(len(population_groups))],
            windows=windows,
            mode="branch",
            span_normalise=True,
        ),
        dtype=np.float64,
    ) / 2.0

    columns = []
    for index in range(len(population_groups)):
        columns.extend((within[:, 2 * index], within[:, 2 * index + 1], between[:, index]))
    tmrca = np.column_stack(columns)
    if not np.all(np.isfinite(tmrca)):
        raise ValueError(f"{path} produced a non-finite TMRCA value.")
    return float(ts.sequence_length), len(samples), tmrca


def write_population_plot(
    path,
    windows,
    values,
    population_names,
    file_count,
    expected_pi=False,
    lower=None,
    upper=None,
):
    metric = "Expected pi" if expected_pi else "Mean pairwise TMRCA"
    y_label = (
        "Expected pairwise diversity per bp, pi"
        if expected_pi
        else "Mean pairwise TMRCA (generations)"
    )
    positions_mb = (windows[:-1] + windows[1:]) / 2.0e6
    panel_count = len(population_names)

    # Match the original analysis script's dependency-free SVG output so this
    # works in the lightweight tskit environment without Matplotlib installed.
    if path.suffix.lower() == ".svg":
        width, height = 700 * panel_count, 540
        left, right, top, bottom, gap = 92, 25, 80, 70, 55
        panel_width = (width - left - right - gap * (panel_count - 1)) / panel_count
        plot_height = height - top - bottom
        x_min, x_max = float(positions_mb[0]), float(positions_mb[-1])
        y_min = float(np.min(values if lower is None else lower))
        y_max = float(np.max(values if upper is None else upper))
        y_pad = 0.05 * (y_max - y_min or 1.0)
        y_min -= y_pad
        y_max += y_pad

        def panel_left(panel_index):
            return left + panel_index * (panel_width + gap)

        def sx(value, panel_index):
            return panel_left(panel_index) + (
                (value - x_min) / (x_max - x_min) * panel_width
            )

        def sy(value):
            return top + (y_max - value) / (y_max - y_min) * plot_height

        elements = [
            (
                f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" '
                f'height="{height}" viewBox="0 0 {width} {height}">'
            ),
            '<rect width="100%" height="100%" fill="white"/>',
            (
                '<style>text{font-family:Arial,sans-serif;fill:#222}'
                '.tick{font-size:13px}.label{font-size:16px}'
                '.panel{font-size:17px;font-weight:600}'
                '.title{font-size:19px;font-weight:600}</style>'
            ),
            (
                f'<text class="title" x="{width / 2}" y="28" '
                f'text-anchor="middle">{metric} by arrangement and population '
                f'({file_count:,} replicates)</text>'
            ),
        ]

        for population_index, population_name in enumerate(population_names):
            axis_left = panel_left(population_index)
            elements.append(
                f'<text class="panel" x="{axis_left + panel_width / 2:.2f}" '
                f'y="57" text-anchor="middle">{population_name}</text>'
            )
            for tick in np.linspace(x_min, x_max, 6):
                x = sx(float(tick), population_index)
                elements.append(
                    f'<line x1="{x:.2f}" y1="{top}" x2="{x:.2f}" '
                    f'y2="{top + plot_height}" stroke="#e6e6e6"/>'
                )
                elements.append(
                    f'<text class="tick" x="{x:.2f}" '
                    f'y="{top + plot_height + 23}" text-anchor="middle">'
                    f'{tick:.1f}</text>'
                )
            for tick in np.linspace(y_min, y_max, 6):
                y = sy(float(tick))
                elements.append(
                    f'<line x1="{axis_left:.2f}" y1="{y:.2f}" '
                    f'x2="{axis_left + panel_width:.2f}" y2="{y:.2f}" '
                    'stroke="#e6e6e6"/>'
                )
                if population_index == 0:
                    tick_label = f"{tick:.4f}" if expected_pi else f"{tick:,.0f}"
                    elements.append(
                        f'<text class="tick" x="{axis_left - 10:.2f}" '
                        f'y="{y + 4:.2f}" text-anchor="end">{tick_label}</text>'
                    )
            elements.extend(
                (
                    f'<line x1="{axis_left:.2f}" y1="{top + plot_height}" '
                    f'x2="{axis_left + panel_width:.2f}" '
                    f'y2="{top + plot_height}" stroke="#333"/>',
                    f'<line x1="{axis_left:.2f}" y1="{top}" '
                    f'x2="{axis_left:.2f}" y2="{top + plot_height}" '
                    'stroke="#333"/>',
                    f'<text class="label" x="{axis_left + panel_width / 2:.2f}" '
                    f'y="{height - 16}" text-anchor="middle">'
                    'Position in inversion (Mb)</text>',
                )
            )

            offset = 3 * population_index
            for pair_index, pair_label in enumerate(PAIR_LABELS):
                column = offset + pair_index
                color = COLORS[pair_index]
                if lower is not None and upper is not None:
                    upper_points = [
                        (sx(float(x), population_index), sy(float(y)))
                        for x, y in zip(positions_mb, upper[:, column])
                    ]
                    lower_points = [
                        (sx(float(x), population_index), sy(float(y)))
                        for x, y in zip(
                            positions_mb[::-1],
                            lower[::-1, column],
                        )
                    ]
                    interval_points = " ".join(
                        f"{x:.2f},{y:.2f}" for x, y in upper_points + lower_points
                    )
                    elements.append(
                        f'<polygon points="{interval_points}" fill="{color}" '
                        'fill-opacity="0.16" stroke="none"/>'
                    )
                points = " ".join(
                    f"{sx(float(x), population_index):.2f},{sy(float(y)):.2f}"
                    for x, y in zip(positions_mb, values[:, column])
                )
                elements.append(
                    f'<polyline points="{points}" fill="none" '
                    f'stroke="{color}" stroke-width="2.5"/>'
                )
                legend_x = axis_left + panel_width - 145
                legend_y = top + 18 + pair_index * 24
                elements.append(
                    f'<line x1="{legend_x:.2f}" y1="{legend_y}" '
                    f'x2="{legend_x + 28:.2f}" y2="{legend_y}" '
                    f'stroke="{color}" stroke-width="3"/>'
                )
                elements.append(
                    f'<text class="tick" x="{legend_x + 36:.2f}" '
                    f'y="{legend_y + 4}">{pair_label}</text>'
                )

        elements.append(
            f'<text class="label" x="20" y="{top + plot_height / 2}" '
            f'text-anchor="middle" transform="rotate(-90 20 '
            f'{top + plot_height / 2})">{y_label}</text>'
        )
        elements.append("</svg>")
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text("\n".join(elements))
        return

    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(
        1,
        panel_count,
        figsize=(7.0 * panel_count, 5.0),
        sharex=True,
        sharey=True,
        squeeze=False,
    )

    for population_index, (axis, population_name) in enumerate(
        zip(axes[0], population_names)
    ):
        offset = 3 * population_index
        for pair_index, pair_label in enumerate(PAIR_LABELS):
            column = offset + pair_index
            if lower is not None and upper is not None:
                axis.fill_between(
                    positions_mb,
                    lower[:, column],
                    upper[:, column],
                    color=COLORS[pair_index],
                    alpha=0.16,
                    linewidth=0,
                )
            axis.plot(
                positions_mb,
                values[:, column],
                color=COLORS[pair_index],
                linewidth=2.0,
                label=pair_label,
            )
        axis.set_title(population_name)
        axis.set_xlabel("Position in inversion (Mb)")
        axis.spines[["top", "right"]].set_visible(False)
        axis.legend(frameon=False)

    axes[0, 0].set_ylabel(y_label)
    fig.suptitle(
        f"{metric} by arrangement and population ({file_count:,} replicates)"
    )
    fig.tight_layout()
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=220, bbox_inches="tight")
    plt.close(fig)


def column_slug(value):
    return re.sub(r"[^a-z0-9]+", "_", value.lower()).strip("_")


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

    population_groups, expected_count = population_arrangement_groups(
        args.arrangements_config
    )
    summarize = partial(
        summarize_tree,
        window_size=args.window_size,
        population_groups=population_groups,
        expected_count=expected_count,
    )

    windows = None
    tmrca_sum = None
    expected_samples = None
    file_count = 0
    replicate_values = [] if args.replicate_interval is not None else None
    for sequence_length, sample_count, tmrca in parallel_map(
        summarize,
        tree_paths(args.trees),
        args.cores,
    ):
        if windows is None:
            windows = window_breaks(sequence_length, args.window_size)
            tmrca_sum = np.zeros_like(tmrca, dtype=np.float64)
            expected_samples = sample_count
        elif not math.isclose(
            sequence_length,
            windows[-1],
            rel_tol=1e-12,
            abs_tol=1e-6,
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

    reported_values = tmrca_sum / file_count
    interval_lower = None
    interval_upper = None
    if replicate_values is not None:
        lower_q, upper_q = args.replicate_interval
        interval_lower, interval_upper = np.quantile(
            np.stack(replicate_values),
            [lower_q, upper_q],
            axis=0,
        )
    if args.mutation_rate is not None:
        reported_values = 2.0 * args.mutation_rate * reported_values
        if interval_lower is not None:
            interval_lower = 2.0 * args.mutation_rate * interval_lower
            interval_upper = 2.0 * args.mutation_rate * interval_upper

    value_columns = []
    for population_name, _, _ in population_groups:
        population_slug = column_slug(population_name)
        for pair_label in PAIR_LABELS:
            pair_slug = pair_label.lower().replace("-", "_")
            if args.mutation_rate is None:
                value_columns.append(
                    f"mean_tmrca_{population_slug}_{pair_slug}_generations"
                )
            else:
                value_columns.append(
                    f"expected_pi_{population_slug}_{pair_slug}_per_bp"
                )

    writer = csv.writer(sys.stdout)
    writer.writerow(
        ["window_left_bp", "window_right_bp", *value_columns, "replicates"]
    )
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
        write_population_plot(
            args.plot,
            windows,
            reported_values,
            [name for name, _, _ in population_groups],
            file_count,
            expected_pi=args.mutation_rate is not None,
            lower=interval_lower,
            upper=interval_upper,
        )

    print(
        f"Summarized {file_count} tree files into {len(windows) - 1} windows ",
        f"for {len(population_groups)} populations.",
        file=sys.stderr,
    )


if __name__ == "__main__":
    main()
