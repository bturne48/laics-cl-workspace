#!/usr/bin/env python3
"""Plot Zambia differentiation, Tajima's D, and LD across In(3R)P and its flanks."""

from __future__ import annotations

import argparse
import csv
from collections import defaultdict
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from dgn_pipeline_common import load_config, path_from


ST_COLOR = "#2166ac"
INV_COLOR = "#d6604d"
BETWEEN_COLOR = "#6a3d9a"


def read_rows(path: Path) -> list[dict]:
    with path.open(newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    if not rows:
        raise ValueError(f"No rows in {path}")
    rows.sort(key=lambda row: (int(row["window_index"]), row.get("arrangement", "")))
    return rows


def window_centers(rows: list[dict]) -> np.ndarray:
    return np.asarray(
        [
            (float(row["genomic_start_1based_inclusive"]) + float(row["genomic_end_1based_inclusive"]))
            / 2e6
            for row in rows
        ]
    )


def add_inversion_context(ax, config: dict, *, label: bool) -> None:
    plot_config = config.get("plot", {})
    inversion_start = float(plot_config["inversion_start_1based_inclusive"]) / 1e6
    inversion_end = float(plot_config["inversion_end_1based_inclusive"]) / 1e6
    ax.axvspan(inversion_start, inversion_end, color="#777777", alpha=0.055, zorder=0)
    ax.axvline(inversion_start, color="#555555", linewidth=0.9, linestyle="--", alpha=0.8)
    ax.axvline(inversion_end, color="#555555", linewidth=0.9, linestyle="--", alpha=0.8)
    if label:
        ax.text(
            (inversion_start + inversion_end) / 2,
            0.965,
            r"$\mathit{In(3R)P}$",
            transform=ax.get_xaxis_transform(),
            ha="center",
            va="top",
            fontsize=8.5,
            color="#444444",
        )
    ax.grid(True, color="#dddddd", linewidth=0.6, alpha=0.8)


def finish_figure(fig, axes, config: dict, title: str) -> None:
    axes[-1].set_xlabel("Position (Mb)")
    axes[0].set_xlim(
        float(config["coordinates"]["source_start"]) / 1e6,
        float(config["coordinates"]["source_end"]) / 1e6,
    )
    fig.suptitle(title, fontsize=13, y=0.995)
    fig.tight_layout(rect=(0, 0.01, 1, 0.975))


def save_figure(fig, output_dir: Path, prefix: str) -> None:
    png = output_dir / f"{prefix}.png"
    pdf = output_dir / f"{prefix}.pdf"
    fig.savefig(png, dpi=220, bbox_inches="tight")
    fig.savefig(pdf, bbox_inches="tight")
    plt.close(fig)
    print(f"Wrote {png}")
    print(f"Wrote {pdf}")


def plot_differentiation(rows: list[dict], config: dict, output_dir: Path) -> None:
    if len(rows) != 104:
        raise ValueError(f"Expected 104 differentiation windows, found {len(rows)}")
    if any(row["passes_callable_filter"] != "1" for row in rows):
        raise ValueError("At least one differentiation window failed callability")
    x = window_centers(rows)
    dxy = np.asarray([float(row["dxy"]) for row in rows])
    fst = np.asarray([float(row["hudson_fst"]) for row in rows])

    fig, axes = plt.subplots(2, 1, figsize=(10.5, 7.2), sharex=True)
    axes[0].plot(x, dxy, color=BETWEEN_COLOR, linewidth=1.7, label=r"$d_{XY}$ ST–INV")
    axes[0].set_ylabel(r"Absolute divergence ($d_{XY}$)")
    axes[0].set_ylim(0, dxy.max() * 1.08)
    axes[0].legend(frameon=False, loc="lower left", fontsize=8.5)

    axes[1].plot(x, fst, color=BETWEEN_COLOR, linewidth=1.7, label=r"Hudson's $F_{ST}$ ST–INV")
    axes[1].axhline(0, color="#777777", linewidth=0.8, alpha=0.75)
    axes[1].set_ylabel(r"Hudson's $F_{ST}$")
    fst_low = min(0.0, float(fst.min()))
    fst_span = float(fst.max()) - fst_low
    axes[1].set_ylim(fst_low - 0.04 * fst_span, float(fst.max()) + 0.08 * fst_span)
    axes[1].legend(frameon=False, loc="lower left", fontsize=8.5)

    for index, ax in enumerate(axes):
        add_inversion_context(ax, config, label=index == 0)
    finish_figure(
        fig,
        axes,
        config,
        r"Zambia: $\mathit{D.\ melanogaster}$ $\mathit{In(3R)P}$ differentiation "
        "in 100-kb windows",
    )
    save_figure(fig, output_dir, "empirical_dxy_fst_100kb_1mb_flanks_zambia")


def plot_tajima_ld(rows: list[dict], config: dict, output_dir: Path) -> None:
    grouped = defaultdict(list)
    for row in rows:
        grouped[row["arrangement"]].append(row)
    for arrangement in ("ST", "INV"):
        grouped[arrangement].sort(key=lambda row: int(row["window_index"]))
        if len(grouped[arrangement]) != 104:
            raise ValueError(
                f"Expected 104 {arrangement} Tajima/LD windows, found {len(grouped[arrangement])}"
            )
        if any(row["passes_complete_callable_filter"] != "1" for row in grouped[arrangement]):
            raise ValueError(f"At least one {arrangement} window failed complete-case callability")

    fig, axes = plt.subplots(2, 1, figsize=(10.5, 7.2), sharex=True)
    for arrangement, color in (("ST", ST_COLOR), ("INV", INV_COLOR)):
        arrangement_rows = grouped[arrangement]
        x = window_centers(arrangement_rows)
        tajima = np.asarray([float(row["tajimas_d"]) for row in arrangement_rows])
        r2 = np.asarray([float(row["mean_r2"]) for row in arrangement_rows])
        axes[0].plot(x, tajima, color=color, linewidth=1.7, label=f"D {arrangement}")
        axes[1].plot(x, r2, color=color, linewidth=1.7, label=rf"$r^2$ {arrangement}")

    axes[0].axhline(0, color="#777777", linewidth=0.8, alpha=0.75)
    axes[0].set_ylabel("Tajima's D")
    axes[0].legend(frameon=False, ncol=2, loc="upper right", fontsize=8.5)
    axes[1].set_ylabel(r"Mean LD ($r^2$, 1–10 kb)")
    axes[1].set_ylim(bottom=0)
    axes[1].legend(frameon=False, ncol=2, loc="upper right", fontsize=8.5)

    for index, ax in enumerate(axes):
        add_inversion_context(ax, config, label=index == 0)
    finish_figure(
        fig,
        axes,
        config,
        r"Zambia: $\mathit{D.\ melanogaster}$ $\mathit{In(3R)P}$ site-frequency spectrum "
        "and linkage disequilibrium",
    )
    save_figure(fig, output_dir, "empirical_tajima_d_ld_100kb_1mb_flanks_zambia")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", default="config/analysis_1mb_flanks.yaml")
    parser.add_argument("--differentiation", help="dXY/Fst TSV")
    parser.add_argument("--within", help="Tajima/LD TSV")
    parser.add_argument("--output-dir", help="Figure output directory")
    args = parser.parse_args()

    config = load_config(args.config)
    results = path_from(config, "results")
    differentiation_path = (
        Path(args.differentiation).expanduser().resolve()
        if args.differentiation
        else results / "empirical_dxy_fst_100kb.tsv"
    )
    within_path = (
        Path(args.within).expanduser().resolve()
        if args.within
        else results / "empirical_tajima_ld_100kb.tsv"
    )
    output_dir = (
        Path(args.output_dir).expanduser().resolve()
        if args.output_dir
        else path_from(config, "figures")
    )
    output_dir.mkdir(parents=True, exist_ok=True)

    plot_differentiation(read_rows(differentiation_path), config, output_dir)
    plot_tajima_ld(read_rows(within_path), config, output_dir)


if __name__ == "__main__":
    main()
