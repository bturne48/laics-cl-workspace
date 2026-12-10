#!/usr/bin/env python3
"""Plot empirical mean pairwise r-squared decay by population."""

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


POPULATION_LABELS = {
    "maple_ridge": "Maple Ridge",
    "pender": "Pender Island",
    "saturna": "Saturna Island",
}

# Match the yellow, blue, and red population mapping used in Howell et al.
POPULATION_COLORS = {
    "maple_ridge": "#E6AB02",
    "pender": "#377EB8",
    "saturna": "#E41A1C",
}


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", required=True)
    parser.add_argument("--png", required=True)
    parser.add_argument("--pdf", required=True)
    parser.add_argument("--title", default="Empirical LD decay")
    parser.add_argument(
        "--population-order", default="maple_ridge,pender,saturna"
    )
    parser.add_argument("--show-monte-carlo-ci", action="store_true")
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    frame = pd.read_csv(args.input, sep="\t", na_values=["NA"])
    required = {
        "population",
        "n_individuals",
        "distance_mid_bp",
        "mean_r2",
        "monte_carlo_se_r2",
    }
    missing = required - set(frame.columns)
    if missing:
        raise ValueError(f"LD table lacks column(s): {', '.join(sorted(missing))}")
    order = [item.strip() for item in args.population_order.split(",") if item.strip()]

    fig, ax = plt.subplots(figsize=(8.4, 5.6))
    for population in order:
        subset = frame[frame["population"] == population].sort_values("distance_mid_bp")
        if subset.empty:
            continue
        x = subset["distance_mid_bp"].to_numpy(dtype=float) / 1e6
        y = subset["mean_r2"].to_numpy(dtype=float)
        se = subset["monte_carlo_se_r2"].to_numpy(dtype=float)
        n_individuals = int(subset["n_individuals"].iloc[0])
        color = POPULATION_COLORS.get(population, None)
        label = POPULATION_LABELS.get(population, population.replace("_", " ").title())
        ax.plot(x, y, color=color, linewidth=2.2, label=f"{label} (n={n_individuals})")
        if args.show_monte_carlo_ci:
            ax.fill_between(
                x,
                np.maximum(y - 1.96 * se, 0),
                y + 1.96 * se,
                color=color,
                alpha=0.16,
                linewidth=0,
            )

    max_distance = frame["distance_end_bp"].max() / 1e6
    ax.set_xlim(0, max_distance)
    ax.set_ylim(bottom=0)
    ax.set_xlabel("Distance between SNPs (Mb)")
    ax.set_ylabel("Average pairwise $r^2$")
    ax.set_title(args.title)
    ax.grid(color="#D9D9D9", linewidth=0.7, alpha=0.75)
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend(frameon=False)
    fig.tight_layout()

    for path in (args.png, args.pdf):
        output = Path(path)
        output.parent.mkdir(parents=True, exist_ok=True)
        if output.suffix.lower() == ".png":
            fig.savefig(output, dpi=240, bbox_inches="tight")
        else:
            fig.savefig(output, bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    main()
