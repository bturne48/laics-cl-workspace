#!/usr/bin/env python3
"""Convert LAiCS ARG mean TMRCA output into expected nucleotide diversity."""

import argparse
import csv
import re
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def yaml_scalar(path, key):
    pattern = re.compile(rf"^\s*{re.escape(key)}\s*:\s*[\"']?([^\"'#]+)")
    for line in path.read_text().splitlines():
        match = pattern.match(line)
        if match:
            return match.group(1).strip()
    raise ValueError(f"Could not find {key} in {path}")


def tmrca_values(path):
    lines = path.read_text().splitlines()
    for index, line in enumerate(lines):
        if line.startswith("Mean TMRCA per site"):
            values = []
            for following in lines[index + 1:]:
                if not following.strip() or following.startswith("Elapsed time"):
                    break
                values.extend(float(value) for value in following.split())
            return np.asarray(values)
    raise ValueError(f"Mean TMRCA per site not found in {path}")


def parse_args():
    parser = argparse.ArgumentParser()
    parser.add_argument("output_log", type=Path)
    parser.add_argument("parameters", type=Path)
    parser.add_argument("--population-size", type=float, required=True)
    parser.add_argument("--mutation-rate", type=float, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--tmrca-output", type=Path)
    parser.add_argument("--csv", type=Path)
    return parser.parse_args()


def main():
    args = parse_args()
    positions = np.asarray([
        float(value)
        for value in yaml_scalar(args.parameters, "SiteNodePositions").split()
    ])
    inversion_left, inversion_right = (
        float(value)
        for value in yaml_scalar(args.parameters, "InversionRange").split()
    )
    replicates = int(yaml_scalar(args.parameters, "NumberOfReplicates"))
    inversion_frequency = float(yaml_scalar(args.parameters, "InversionFrequency"))
    scaled_tmrca = tmrca_values(args.output_log)
    if len(positions) != len(scaled_tmrca):
        raise ValueError(
            f"Found {len(positions)} positions but {len(scaled_tmrca)} TMRCA values"
        )

    tmrca_generations = scaled_tmrca * args.population_size
    expected_pi = 2.0 * args.mutation_rate * tmrca_generations

    csv_path = args.csv or args.output.with_suffix(".csv")
    csv_path.parent.mkdir(parents=True, exist_ok=True)
    with csv_path.open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow([
            "position_bp", "scaled_tmrca", "tmrca_generations", "expected_pi"
        ])
        writer.writerows(zip(positions, scaled_tmrca, tmrca_generations, expected_pi))

    fig, ax = plt.subplots(figsize=(9.0, 5.2))
    ax.axvspan(
        inversion_left / 1e6,
        inversion_right / 1e6,
        color="#CC6677",
        alpha=0.14,
        label="Inversion",
    )
    ax.plot(positions / 1e6, expected_pi, color="#4477AA", linewidth=2.2,
            marker="o", markersize=3, label="Mean TMRCA-derived $\\pi$")
    ax.axvline(inversion_left / 1e6, color="#AA3344", linestyle="--", linewidth=1)
    ax.axvline(inversion_right / 1e6, color="#AA3344", linestyle="--", linewidth=1)
    ax.set(
        xlabel="Chromosomal position (Mb)",
        ylabel="TMRCA-derived nucleotide diversity, $\\pi$ per bp",
        title=(
            "ARG balancing-selection check\n"
            f"{replicates:,} random chromosome pairs; "
            f"$f_{{\\mathrm{{inv}}}}={inversion_frequency:.2f}$; "
            f"$\\mu={args.mutation_rate:g}$"
        ),
    )
    ax.ticklabel_format(axis="y", style="sci", scilimits=(-2, 2))
    ax.legend(frameon=False)
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    args.output.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(args.output, dpi=220, bbox_inches="tight")
    plt.close(fig)

    tmrca_output = args.tmrca_output or args.output.with_name(
        args.output.stem.replace("expected_pi", "mean_tmrca") + args.output.suffix
    )
    fig, ax = plt.subplots(figsize=(9.0, 5.2))
    ax.axvspan(
        inversion_left / 1e6,
        inversion_right / 1e6,
        color="#CC6677",
        alpha=0.14,
        label="Inversion",
    )
    ax.plot(
        positions / 1e6,
        tmrca_generations,
        color="#4477AA",
        linewidth=2.2,
        marker="o",
        markersize=3,
        label="Mean simulated pairwise TMRCA",
    )
    ax.axvline(inversion_left / 1e6, color="#AA3344", linestyle="--", linewidth=1)
    ax.axvline(inversion_right / 1e6, color="#AA3344", linestyle="--", linewidth=1)
    ax.set(
        xlabel="Chromosomal position (Mb)",
        ylabel="Mean pairwise TMRCA (generations)",
        title=(
            "ARG balancing-selection check\n"
            f"{replicates:,} random chromosome pairs; "
            f"$f_{{\\mathrm{{inv}}}}={inversion_frequency:.2f}$"
        ),
    )
    ax.legend(frameon=False)
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    tmrca_output.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(tmrca_output, dpi=220, bbox_inches="tight")
    plt.close(fig)

    print(f"Wrote {args.output}")
    print(f"Wrote {tmrca_output}")
    print(f"Wrote {csv_path}")


if __name__ == "__main__":
    main()
