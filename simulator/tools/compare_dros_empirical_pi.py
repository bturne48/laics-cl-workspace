#!/usr/bin/env python3
"""Convert arrangement-specific TMRCA to pi and compare with empirical DGN pi."""

from __future__ import annotations

import argparse
import csv
from collections import defaultdict
from pathlib import Path

TMRCA_COLUMNS = {
    "ST": "mean_tmrca_st_st_generations",
    "INV": "mean_tmrca_inv_inv_generations",
    "ST_INV": "mean_tmrca_st_inv_generations",
}


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("tmrca_csv", type=Path)
    parser.add_argument("empirical_tsv", type=Path)
    parser.add_argument("--mutation-rate", type=float, required=True)
    parser.add_argument("--inversion-start", type=int, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--variant", default="unmasked")
    parser.add_argument("--population-id", default="pop0")
    return parser.parse_args()


def read_simulated(path: Path, mutation_rate: float) -> list[dict]:
    rows = []
    with path.open(newline="") as handle:
        for row in csv.DictReader(handle):
            left = int(row["window_left_bp"])
            right = int(row["window_right_bp"])
            result = {
                "window_left_bp": left,
                "window_right_bp": right,
                "replicates": int(row["replicates"]),
            }
            for group, column in TMRCA_COLUMNS.items():
                tmrca = float(row[column])
                result[f"tmrca_{group}"] = tmrca
                result[f"pi_{group}"] = 2.0 * mutation_rate * tmrca
            rows.append(result)
    if not rows:
        raise ValueError(f"No simulated rows in {path}")
    return rows


def aggregate_simulated(rows: list[dict], window_size: int = 100_000) -> list[dict]:
    grouped = defaultdict(list)
    for row in rows:
        grouped[row["window_left_bp"] // window_size].append(row)

    aggregated = []
    for index in sorted(grouped):
        members = grouped[index]
        left = min(row["window_left_bp"] for row in members)
        right = max(row["window_right_bp"] for row in members)
        span = sum(row["window_right_bp"] - row["window_left_bp"] for row in members)
        result = {
            "window_index": index,
            "window_left_bp": left,
            "window_right_bp": right,
            "simulated_span_bp": span,
            "replicates": min(row["replicates"] for row in members),
        }
        for group in TMRCA_COLUMNS:
            result[f"pi_{group}"] = sum(
                row[f"pi_{group}"]
                * (row["window_right_bp"] - row["window_left_bp"])
                for row in members
            ) / span
        aggregated.append(result)
    return aggregated


def read_empirical(path: Path, variant: str, population_id: str) -> dict:
    values = {}
    with path.open(newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if (
                row["variant"] != variant
                or row["cohort"] != "primary"
                or row["population_id"] != population_id
                or row["arrangement"] not in {"ST", "INV"}
            ):
                continue
            index = int(row["window_index"])
            key = (index, row["arrangement"])
            if key in values:
                raise ValueError(f"Duplicate empirical row {key}")
            values[key] = row
    if not values:
        raise ValueError(f"No matching empirical rows in {path}")
    return values


def write_10kb(path: Path, rows: list[dict], inversion_start: int) -> None:
    fields = [
        "window_left_bp",
        "window_right_bp",
        "genomic_start_1based_inclusive",
        "genomic_end_1based_inclusive",
        "mean_tmrca_st_st_generations",
        "expected_pi_st_st",
        "mean_tmrca_inv_inv_generations",
        "expected_pi_inv_inv",
        "mean_tmrca_st_inv_generations",
        "expected_divergence_st_inv",
        "replicates",
    ]
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        for row in rows:
            writer.writerow(
                {
                    "window_left_bp": row["window_left_bp"],
                    "window_right_bp": row["window_right_bp"],
                    "genomic_start_1based_inclusive": inversion_start
                    + row["window_left_bp"],
                    "genomic_end_1based_inclusive": inversion_start
                    + row["window_right_bp"]
                    - 1,
                    "mean_tmrca_st_st_generations": f'{row["tmrca_ST"]:.12g}',
                    "expected_pi_st_st": f'{row["pi_ST"]:.12g}',
                    "mean_tmrca_inv_inv_generations": f'{row["tmrca_INV"]:.12g}',
                    "expected_pi_inv_inv": f'{row["pi_INV"]:.12g}',
                    "mean_tmrca_st_inv_generations": f'{row["tmrca_ST_INV"]:.12g}',
                    "expected_divergence_st_inv": f'{row["pi_ST_INV"]:.12g}',
                    "replicates": row["replicates"],
                }
            )


def write_comparison(
    path: Path,
    simulated: list[dict],
    empirical: dict,
    inversion_start: int,
) -> list[dict]:
    rows = []
    for sim in simulated:
        index = sim["window_index"]
        st = empirical.get((index, "ST"))
        inv = empirical.get((index, "INV"))
        if st is None or inv is None:
            raise ValueError(f"Missing empirical ST or INV row for window {index}")
        genomic_start = inversion_start + sim["window_left_bp"]
        genomic_end = inversion_start + sim["window_right_bp"] - 1
        if int(st["genomic_start_1based_inclusive"]) != genomic_start:
            raise ValueError(f"Coordinate mismatch in empirical window {index}")
        rows.append(
            {
                "window_index": index,
                "genomic_start_1based_inclusive": genomic_start,
                "genomic_end_1based_inclusive": genomic_end,
                "simulated_span_bp": sim["simulated_span_bp"],
                "empirical_span_bp": int(st["window_length"]),
                "simulated_pi_ST": sim["pi_ST"],
                "empirical_pi_ST": float(st["pi_unfiltered"]),
                "empirical_difference_pair_sites_ST": int(st["difference_pair_sites"]),
                "empirical_callable_pair_sites_ST": int(st["callable_pair_sites"]),
                "simulated_pi_INV": sim["pi_INV"],
                "empirical_pi_INV": float(inv["pi_unfiltered"]),
                "empirical_difference_pair_sites_INV": int(inv["difference_pair_sites"]),
                "empirical_callable_pair_sites_INV": int(inv["callable_pair_sites"]),
                "simulated_divergence_ST_INV": sim["pi_ST_INV"],
                "replicates": sim["replicates"],
            }
        )

    fields = list(rows[0])
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)
    return rows


def mean(rows: list[dict], key: str) -> float:
    weights = [row["simulated_span_bp"] for row in rows]
    return sum(row[key] * weight for row, weight in zip(rows, weights)) / sum(weights)


def empirical_aggregate_pi(rows: list[dict], group: str) -> float:
    differences = sum(row[f"empirical_difference_pair_sites_{group}"] for row in rows)
    callable_sites = sum(row[f"empirical_callable_pair_sites_{group}"] for row in rows)
    return differences / callable_sites


def plot_comparison(path: Path, rows: list[dict], mutation_rate: float) -> None:
    x = [
        (row["genomic_start_1based_inclusive"] + row["genomic_end_1based_inclusive"])
        / 2e6
        for row in rows
    ]
    styles = {
        "ST": ("Standard arrangement", "#2166ac"),
        "INV": ("Inverted arrangement", "#d6604d"),
    }
    width, height = 1100, 760
    left, right, top, bottom, gap = 105, 30, 80, 65, 55
    panel_width = width - left - right
    panel_height = (height - top - bottom - gap) / 2
    x_min, x_max = min(x), max(x)
    all_y = [
        row[key]
        for row in rows
        for key in (
            "empirical_pi_ST",
            "simulated_pi_ST",
            "empirical_pi_INV",
            "simulated_pi_INV",
        )
    ]
    y_min, y_max = 0.0, max(all_y) * 1.08

    def sx(value: float) -> float:
        return left + (value - x_min) / (x_max - x_min) * panel_width

    def sy(value: float, panel_top: float) -> float:
        return panel_top + (y_max - value) / (y_max - y_min) * panel_height

    elements = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}">',
        '<rect width="100%" height="100%" fill="white"/>',
        '<style>text{font-family:Arial,sans-serif;fill:#222}.tick{font-size:13px}.label{font-size:16px}.panel{font-size:16px;font-weight:600}.title{font-size:21px}</style>',
        f'<text class="title" x="{width / 2}" y="34" text-anchor="middle"><tspan font-style="italic">D. melanogaster</tspan> <tspan font-style="italic">In(3R)P</tspan>: empirical and simulated π</text>',
        f'<text class="tick" x="{width / 2}" y="58" text-anchor="middle">Expected simulation diversity uses μ = {mutation_rate:.2e} per site per generation</text>',
    ]

    for panel_index, (group, (panel_title, empirical_color)) in enumerate(styles.items()):
        panel_top = top + panel_index * (panel_height + gap)
        panel_bottom = panel_top + panel_height
        for tick_index in range(6):
            y_value = y_min + (y_max - y_min) * tick_index / 5
            y_coord = sy(y_value, panel_top)
            elements.append(
                f'<line x1="{left}" y1="{y_coord:.2f}" x2="{left + panel_width}" y2="{y_coord:.2f}" stroke="#e0e0e0" stroke-width="1"/>'
            )
            elements.append(
                f'<text class="tick" x="{left - 10}" y="{y_coord + 4:.2f}" text-anchor="end">{y_value:.3f}</text>'
            )
        for tick_index in range(6):
            x_value = x_min + (x_max - x_min) * tick_index / 5
            x_coord = sx(x_value)
            elements.append(
                f'<line x1="{x_coord:.2f}" y1="{panel_top}" x2="{x_coord:.2f}" y2="{panel_bottom}" stroke="#eeeeee" stroke-width="1"/>'
            )
            if panel_index == 1:
                elements.append(
                    f'<text class="tick" x="{x_coord:.2f}" y="{panel_bottom + 23:.2f}" text-anchor="middle">{x_value:.1f}</text>'
                )
        elements.extend(
            (
                f'<line x1="{left}" y1="{panel_bottom}" x2="{left + panel_width}" y2="{panel_bottom}" stroke="#333"/>',
                f'<line x1="{left}" y1="{panel_top}" x2="{left}" y2="{panel_bottom}" stroke="#333"/>',
                f'<text class="panel" x="{left + 8}" y="{panel_top + 22}">{panel_title}</text>',
            )
        )
        empirical_points = " ".join(
            f"{sx(x_value):.2f},{sy(row[f'empirical_pi_{group}'], panel_top):.2f}"
            for x_value, row in zip(x, rows)
        )
        simulated_points = " ".join(
            f"{sx(x_value):.2f},{sy(row[f'simulated_pi_{group}'], panel_top):.2f}"
            for x_value, row in zip(x, rows)
        )
        elements.append(
            f'<polyline points="{empirical_points}" fill="none" stroke="{empirical_color}" stroke-width="2.2"/>'
        )
        elements.append(
            f'<polyline points="{simulated_points}" fill="none" stroke="#222222" stroke-width="2.2" stroke-dasharray="8 5"/>'
        )
        legend_x = left + panel_width - 185
        legend_y = panel_top + 22
        elements.extend(
            (
                f'<line x1="{legend_x}" y1="{legend_y}" x2="{legend_x + 34}" y2="{legend_y}" stroke="{empirical_color}" stroke-width="2.2"/>',
                f'<text class="tick" x="{legend_x + 42}" y="{legend_y + 4}">Empirical Zambia</text>',
                f'<line x1="{legend_x}" y1="{legend_y + 22}" x2="{legend_x + 34}" y2="{legend_y + 22}" stroke="#222" stroke-width="2.2" stroke-dasharray="8 5"/>',
                f'<text class="tick" x="{legend_x + 42}" y="{legend_y + 26}">LAICS expectation</text>',
            )
        )

    elements.extend(
        (
            f'<text class="label" x="{left + panel_width / 2}" y="{height - 16}" text-anchor="middle">Position (Mb)</text>',
            f'<text class="label" x="22" y="{top + (2 * panel_height + gap) / 2}" text-anchor="middle" transform="rotate(-90 22 {top + (2 * panel_height + gap) / 2})">Nucleotide diversity (π)</text>',
            "</svg>",
        )
    )
    path.write_text("\n".join(elements) + "\n")


def main() -> None:
    args = parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    simulated_10kb = read_simulated(args.tmrca_csv, args.mutation_rate)
    simulated_100kb = aggregate_simulated(simulated_10kb)
    empirical = read_empirical(args.empirical_tsv, args.variant, args.population_id)

    pi_10kb = args.output_dir / "expected_pi_by_arrangement_10kb.csv"
    comparison = args.output_dir / "simulated_empirical_pi_100kb.csv"
    figure = args.output_dir / "simulated_empirical_pi_100kb.svg"
    write_10kb(pi_10kb, simulated_10kb, args.inversion_start)
    rows = write_comparison(comparison, simulated_100kb, empirical, args.inversion_start)
    plot_comparison(figure, rows, args.mutation_rate)

    print(f"Wrote {pi_10kb}")
    print(f"Wrote {comparison}")
    print(f"Wrote {figure}")
    for group in ("ST", "INV"):
        simulated_mean = mean(rows, f"simulated_pi_{group}")
        empirical_mean = empirical_aggregate_pi(rows, group)
        print(
            f"{group}: simulated={simulated_mean:.9g} "
            f"empirical={empirical_mean:.9g} ratio={simulated_mean / empirical_mean:.6g}"
        )
    print(f"ST_INV simulated divergence={mean(rows, 'simulated_divergence_ST_INV'):.9g}")


if __name__ == "__main__":
    main()
