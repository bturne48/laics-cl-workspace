#!/usr/bin/env python3
"""Plot whole-inversion pi and dXY distributions across tree replicates."""

import argparse
import csv
import html
import math
import sys
from functools import partial
from pathlib import Path

import numpy as np
import tskit

from mean_tmrca_windows import parallel_map, tree_paths
from mean_tmrca_windows_by_population import population_arrangement_groups


METRICS = (
    ("pi_st", "pi ST"),
    ("pi_inv", "pi INV"),
    ("dxy", "dXY ST-INV"),
)


def parse_args():
    parser = argparse.ArgumentParser(
        description=(
            "Calculate one whole-inversion arrangement statistic per tree "
            "replicate and plot its distribution."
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
        "--mutation-rate",
        type=float,
        default=5e-9,
        help="Per-bp, per-generation mutation rate (default: 5e-9).",
    )
    parser.add_argument(
        "--empirical",
        nargs=4,
        action="append",
        metavar=("POPULATION", "PI_ST", "PI_INV", "DXY"),
        required=True,
        help=(
            "Empirical values for one population. Repeat once per sampled "
            "population."
        ),
    )
    parser.add_argument(
        "--cores",
        type=int,
        default=1,
        help="Number of worker processes (default: 1).",
    )
    parser.add_argument(
        "--progress-every",
        type=int,
        default=1_000,
        help="Report progress every N files; 0 disables it (default: 1000).",
    )
    parser.add_argument(
        "--bins",
        type=int,
        default=30,
        help="Number of histogram bins (default: 30).",
    )
    parser.add_argument(
        "--plot",
        type=Path,
        required=True,
        help="Output SVG path.",
    )
    parser.add_argument(
        "--summary",
        type=Path,
        help="Optional CSV path for distribution summaries.",
    )
    return parser.parse_args()


def empirical_values(entries):
    values = {}
    for population, pi_st, pi_inv, dxy in entries:
        key = population.casefold()
        if key in values:
            raise ValueError(f"Duplicate empirical population: {population}")
        numbers = np.asarray([pi_st, pi_inv, dxy], dtype=np.float64)
        if not np.all(np.isfinite(numbers)) or np.any(numbers < 0.0):
            raise ValueError(
                f"Empirical values for {population} must be finite and nonnegative."
            )
        values[key] = numbers
    return values


def summarize_replicate(path, population_groups, expected_count, mutation_rate):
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

    sample_populations = ts.tables.nodes.population[samples]
    observed_population_ids = set()
    sample_sets = []
    for population_name, standard, inverted in population_groups:
        configured_samples = np.concatenate((standard, inverted))
        population_ids = np.unique(sample_populations[configured_samples])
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

    # Branch diversity is the mean path length between time-zero samples. Its
    # value is 2*TMRCA, so multiplying by mu gives expected pairwise diversity.
    within_branch = np.asarray(
        ts.diversity(
            sample_sets=sample_sets,
            mode="branch",
            span_normalise=True,
        ),
        dtype=np.float64,
    )
    between_branch = np.asarray(
        ts.divergence(
            sample_sets=sample_sets,
            indexes=[
                (2 * index, 2 * index + 1)
                for index in range(len(population_groups))
            ],
            mode="branch",
            span_normalise=True,
        ),
        dtype=np.float64,
    )

    values = []
    for index in range(len(population_groups)):
        values.extend(
            (
                mutation_rate * within_branch[2 * index],
                mutation_rate * within_branch[2 * index + 1],
                mutation_rate * between_branch[index],
            )
        )
    values = np.asarray(values, dtype=np.float64)
    if not np.all(np.isfinite(values)):
        raise ValueError(f"{path} produced a non-finite statistic.")
    return str(path), values


def percentile_rank(values, empirical):
    below = np.count_nonzero(values < empirical)
    equal = np.count_nonzero(values == empirical)
    return 100.0 * (below + 0.5 * equal) / len(values)


def distribution_summaries(values, population_names, empirical):
    rows = []
    for population_index, population_name in enumerate(population_names):
        for metric_index, (metric_key, _) in enumerate(METRICS):
            column = 3 * population_index + metric_index
            distribution = values[:, column]
            observed = empirical[population_name.casefold()][metric_index]
            rows.append(
                {
                    "population": population_name,
                    "metric": metric_key,
                    "replicates": len(distribution),
                    "mean": float(np.mean(distribution)),
                    "median": float(np.median(distribution)),
                    "q05": float(np.quantile(distribution, 0.05)),
                    "q95": float(np.quantile(distribution, 0.95)),
                    "empirical": float(observed),
                    "empirical_percentile": percentile_rank(
                        distribution,
                        observed,
                    ),
                }
            )
    return rows


def write_summary(path, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)


def svg_text(value):
    return html.escape(str(value))


def write_plot(path, values, population_names, empirical, bins, mutation_rate):
    if path.suffix.lower() != ".svg":
        raise ValueError("--plot must end in .svg.")

    rows = len(population_names)
    columns = len(METRICS)
    width, height = 450 * columns, 345 * rows + 105
    left, right, top, bottom = 78, 24, 82, 58
    horizontal_gap, vertical_gap = 42, 70
    panel_width = (
        width - left - right - horizontal_gap * (columns - 1)
    ) / columns
    panel_height = (
        height - top - bottom - vertical_gap * (rows - 1)
    ) / rows

    elements = [
        (
            f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" '
            f'height="{height}" viewBox="0 0 {width} {height}">'
        ),
        '<rect width="100%" height="100%" fill="white"/>',
        (
            '<style>text{font-family:Arial,sans-serif;fill:#222}'
            '.tick{font-size:12px}.axis{font-size:13px}'
            '.panel{font-size:15px;font-weight:600}'
            '.title{font-size:20px;font-weight:600}'
            '.note{font-size:12px}</style>'
        ),
        (
            f'<text class="title" x="{width / 2}" y="27" '
            f'text-anchor="middle">Whole-inversion replicate distributions '
            f'({len(values):,} replicates)</text>'
        ),
        (
            f'<text class="note" x="{width / 2}" y="48" '
            f'text-anchor="middle">Expected diversity using mutation rate '
            f'{mutation_rate:.3g}; red = empirical, blue = simulation mean, '
            'dashed = 5th-95th percentiles</text>'
        ),
    ]

    for population_index, population_name in enumerate(population_names):
        for metric_index, (_, metric_label) in enumerate(METRICS):
            column = 3 * population_index + metric_index
            distribution = values[:, column]
            observed = empirical[population_name.casefold()][metric_index]
            mean = float(np.mean(distribution))
            q05, q95 = np.quantile(distribution, [0.05, 0.95])
            percentile = percentile_rank(distribution, observed)
            counts, edges = np.histogram(distribution, bins=bins)

            panel_left = left + metric_index * (panel_width + horizontal_gap)
            panel_top = top + population_index * (panel_height + vertical_gap)
            x_data_min = min(float(edges[0]), observed)
            x_data_max = max(float(edges[-1]), observed)
            x_pad = 0.04 * (x_data_max - x_data_min or 1.0)
            x_min, x_max = x_data_min - x_pad, x_data_max + x_pad
            y_max = max(int(np.max(counts)), 1)

            def sx(value):
                return panel_left + (value - x_min) / (x_max - x_min) * panel_width

            def sy(value):
                return panel_top + (y_max - value) / y_max * panel_height

            for y_tick in np.linspace(0, y_max, 4):
                y = sy(float(y_tick))
                elements.append(
                    f'<line x1="{panel_left:.2f}" y1="{y:.2f}" '
                    f'x2="{panel_left + panel_width:.2f}" y2="{y:.2f}" '
                    'stroke="#ededed"/>'
                )
                if metric_index == 0:
                    elements.append(
                        f'<text class="tick" x="{panel_left - 8:.2f}" '
                        f'y="{y + 4:.2f}" text-anchor="end">'
                        f'{int(round(y_tick))}</text>'
                    )

            for x_tick in np.linspace(x_min, x_max, 5):
                x = sx(float(x_tick))
                elements.append(
                    f'<line x1="{x:.2f}" y1="{panel_top}" x2="{x:.2f}" '
                    f'y2="{panel_top + panel_height}" stroke="#f1f1f1"/>'
                )
                elements.append(
                    f'<text class="tick" x="{x:.2f}" '
                    f'y="{panel_top + panel_height + 20}" text-anchor="middle">'
                    f'{x_tick:.4f}</text>'
                )

            for bin_index, count in enumerate(counts):
                x1 = sx(float(edges[bin_index]))
                x2 = sx(float(edges[bin_index + 1]))
                y = sy(float(count))
                elements.append(
                    f'<rect x="{x1 + 0.5:.2f}" y="{y:.2f}" '
                    f'width="{max(x2 - x1 - 1.0, 0.2):.2f}" '
                    f'height="{panel_top + panel_height - y:.2f}" '
                    'fill="#9ecae1" stroke="#ffffff" stroke-width="0.5"/>'
                )

            for value in (float(q05), float(q95)):
                x = sx(value)
                elements.append(
                    f'<line x1="{x:.2f}" y1="{panel_top}" x2="{x:.2f}" '
                    f'y2="{panel_top + panel_height}" stroke="#555" '
                    'stroke-width="1.5" stroke-dasharray="5,4"/>'
                )
            mean_x = sx(mean)
            empirical_x = sx(observed)
            elements.extend(
                (
                    f'<line x1="{mean_x:.2f}" y1="{panel_top}" '
                    f'x2="{mean_x:.2f}" y2="{panel_top + panel_height}" '
                    'stroke="#2166ac" stroke-width="2.5"/>',
                    f'<line x1="{empirical_x:.2f}" y1="{panel_top}" '
                    f'x2="{empirical_x:.2f}" '
                    f'y2="{panel_top + panel_height}" '
                    'stroke="#b2182b" stroke-width="2.5"/>',
                    f'<line x1="{panel_left:.2f}" '
                    f'y1="{panel_top + panel_height}" '
                    f'x2="{panel_left + panel_width:.2f}" '
                    f'y2="{panel_top + panel_height}" stroke="#333"/>',
                    f'<line x1="{panel_left:.2f}" y1="{panel_top}" '
                    f'x2="{panel_left:.2f}" '
                    f'y2="{panel_top + panel_height}" stroke="#333"/>',
                )
            )

            title = f"{population_name}: {metric_label}"
            elements.append(
                f'<text class="panel" x="{panel_left + panel_width / 2:.2f}" '
                f'y="{panel_top - 15}" text-anchor="middle">'
                f'{svg_text(title)}</text>'
            )
            note = (
                f"mean={mean:.4f}; 5-95%={q05:.4f}-{q95:.4f}; "
                f"empirical percentile={percentile:.1f}%"
            )
            elements.append(
                f'<text class="note" x="{panel_left + panel_width / 2:.2f}" '
                f'y="{panel_top + panel_height + 38}" text-anchor="middle">'
                f'{svg_text(note)}</text>'
            )

    elements.append(
        f'<text class="axis" x="18" y="{height / 2}" text-anchor="middle" '
        f'transform="rotate(-90 18 {height / 2})">Replicate count</text>'
    )
    elements.append("</svg>")
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(elements))


def main():
    args = parse_args()
    if not math.isfinite(args.mutation_rate) or args.mutation_rate < 0.0:
        raise ValueError("--mutation-rate must be finite and nonnegative.")
    if args.cores <= 0:
        raise ValueError("--cores must be positive.")
    if args.progress_every < 0:
        raise ValueError("--progress-every must be nonnegative.")
    if args.bins <= 0:
        raise ValueError("--bins must be positive.")

    population_groups, expected_count = population_arrangement_groups(
        args.arrangements_config
    )
    population_names = [name for name, _, _ in population_groups]
    empirical = empirical_values(args.empirical)
    configured_keys = {name.casefold() for name in population_names}
    if set(empirical) != configured_keys:
        raise ValueError(
            "--empirical populations must exactly match sampled populations: "
            + ", ".join(population_names)
        )

    summarize = partial(
        summarize_replicate,
        population_groups=population_groups,
        expected_count=expected_count,
        mutation_rate=args.mutation_rate,
    )
    paths = sorted(tree_paths(args.trees))
    results = parallel_map(summarize, paths, args.cores)
    replicate_paths = []
    replicate_values = []
    for replicate_path, values in results:
        replicate_paths.append(replicate_path)
        replicate_values.append(values)
        if args.progress_every and len(replicate_values) % args.progress_every == 0:
            print(
                f"Processed {len(replicate_values)} tree files",
                file=sys.stderr,
                flush=True,
            )
    if not replicate_values:
        raise ValueError(f"No .trees files found under {args.trees}.")
    values = np.stack(replicate_values)

    writer = csv.writer(sys.stdout)
    columns = []
    for population_name in population_names:
        population_key = population_name.lower().replace("-", "_")
        columns.extend(
            (
                f"{population_key}_pi_st",
                f"{population_key}_pi_inv",
                f"{population_key}_dxy_st_inv",
            )
        )
    writer.writerow(["tree_file", *columns])
    for replicate_path, row in zip(replicate_paths, values):
        writer.writerow([replicate_path, *(f"{value:.12g}" for value in row)])

    summaries = distribution_summaries(values, population_names, empirical)
    if args.summary is not None:
        write_summary(args.summary, summaries)
    write_plot(
        args.plot,
        values,
        population_names,
        empirical,
        args.bins,
        args.mutation_rate,
    )
    print(
        f"Summarized {len(values)} whole-inversion tree replicates.",
        file=sys.stderr,
    )
    for row in summaries:
        print(
            f"{row['population']} {row['metric']}: mean={row['mean']:.6g}, "
            f"5-95%={row['q05']:.6g}-{row['q95']:.6g}, "
            f"empirical={row['empirical']:.6g} "
            f"({row['empirical_percentile']:.1f}th percentile)",
            file=sys.stderr,
        )


if __name__ == "__main__":
    main()
