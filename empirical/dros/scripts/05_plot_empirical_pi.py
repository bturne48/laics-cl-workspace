#!/usr/bin/env python3
"""Plot empirical 100-kb pi for the four primary deme-by-arrangement groups."""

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


GROUP_STYLE = {
    ("pop0", "ST"): ("ZI-ST", "#2166ac"),
    ("pop0", "INV"): ("ZI-INV", "#d6604d"),
    ("pop1", "ST"): ("WA-ST", "#1b9e77"),
    ("pop1", "INV"): ("WA-INV", "#984ea3"),
}

POPULATION_LABEL = {
    "pop0": "Zambia",
    "pop1": "West Africa",
}


def read_primary_rows(path: Path) -> dict:
    grouped = defaultdict(list)
    with path.open(newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if row["cohort"] != "primary":
                continue
            key = (row["variant"], row["population_id"], row["arrangement"])
            grouped[key].append(row)
    for rows in grouped.values():
        rows.sort(key=lambda row: int(row["window_index"]))
    return grouped


def read_whole_arm_rows(path: Path) -> dict:
    summaries = {}
    with path.open(newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if row["cohort"] != "primary":
                continue
            key = (row["variant"], row["population_id"], row["arrangement"])
            if key in summaries:
                raise ValueError(f"Duplicate whole-arm summary for {key} in {path}")
            summaries[key] = row
    return summaries


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", default="config/analysis.yaml")
    parser.add_argument("--input", help="Empirical TSV; defaults to configured results")
    parser.add_argument("--output-dir", help="Figure directory; defaults to configured figures")
    parser.add_argument("--prefix", default="empirical_pi_100kb", help="Output filename prefix")
    parser.add_argument(
        "--population-id",
        choices=tuple(POPULATION_LABEL),
        help="Plot only one population (default: plot all populations)",
    )
    parser.add_argument(
        "--whole-arm-pi",
        help="Optional whole-arm summary TSV used for horizontal pi reference lines",
    )
    parser.add_argument(
        "--variant",
        choices=("both", "unmasked", "ibd_admixture_masked"),
        default="both",
        help="Mask variant to plot (default: both panels)",
    )
    parser.add_argument(
        "--hide-footnote",
        action="store_true",
        help="Omit the estimator note below the x-axis",
    )
    args = parser.parse_args()

    config = load_config(args.config)
    input_path = (
        Path(args.input).expanduser().resolve()
        if args.input
        else path_from(config, "results") / "empirical_100kb.tsv"
    )
    output_dir = (
        Path(args.output_dir).expanduser().resolve()
        if args.output_dir
        else path_from(config, "figures")
    )
    output_dir.mkdir(parents=True, exist_ok=True)
    grouped = read_primary_rows(input_path)
    whole_arm_path = (
        Path(args.whole_arm_pi).expanduser().resolve() if args.whole_arm_pi else None
    )
    whole_arm = read_whole_arm_rows(whole_arm_path) if whole_arm_path else None
    if whole_arm is not None and args.population_id is None:
        raise ValueError("--whole-arm-pi requires --population-id for a pooled reference")
    group_styles = {
        key: style
        for key, style in GROUP_STYLE.items()
        if args.population_id is None or key[0] == args.population_id
    }

    all_variants = (
        ("unmasked", "Unmasked DGN consensus"),
        ("ibd_admixture_masked", "IBD + admixture masked"),
    )
    variants = (
        all_variants
        if args.variant == "both"
        else tuple(item for item in all_variants if item[0] == args.variant)
    )
    single_panel = len(variants) == 1
    fig, axes = plt.subplots(
        len(variants),
        1,
        figsize=(10.5, 4.7 if single_panel else 7.2),
        sharex=True,
        sharey=True,
    )
    axes = np.atleast_1d(axes)
    all_pi = []
    any_failed = False
    for ax, (variant, title) in zip(axes, variants):
        for group_key, (label, color) in group_styles.items():
            rows = grouped[(variant, *group_key)]
            if not rows:
                raise ValueError(
                    f"No primary rows for variant={variant}, population={group_key[0]}, "
                    f"arrangement={group_key[1]} in {input_path}"
                )
            if args.population_id is not None:
                label = f"π {group_key[1]}"
            x = np.asarray(
                [
                    (float(row["genomic_start_1based_inclusive"]) + float(row["genomic_end_1based_inclusive"]))
                    / 2e6
                    for row in rows
                ]
            )
            y = np.asarray([float(row["pi_unfiltered"]) for row in rows])
            passed = np.asarray([row["passes_callable_filter"] == "1" for row in rows])
            any_failed = any_failed or not passed.all()
            all_pi.extend(y.tolist())
            if passed.all():
                ax.plot(x, y, color=color, linewidth=1.7, label=label)
            else:
                # Retain the raw trajectory for auditability, but visually mark
                # estimates that did not meet the configured callability rule.
                ax.plot(
                    x,
                    y,
                    color=color,
                    linewidth=1.25,
                    linestyle=":",
                    alpha=0.72,
                    label=f"{label} (below callability threshold)",
                )
                if passed.any():
                    valid = np.where(passed, y, np.nan)
                    ax.plot(x, valid, color=color, linewidth=1.8)
                ax.scatter(
                    x[~passed],
                    y[~passed],
                    color=color,
                    marker="x",
                    s=18,
                    linewidths=0.8,
                    alpha=0.7,
                )
        if whole_arm is not None:
            summary_key = (variant, args.population_id, "ALL")
            if summary_key not in whole_arm:
                raise ValueError(f"No pooled whole-arm summary for {summary_key} in {whole_arm_path}")
            summary = whole_arm[summary_key]
            if summary["passes_callable_filter"] != "1" or not summary["pi"]:
                raise ValueError(f"Whole-arm summary for {summary_key} failed callability")
            whole_arm_pi = float(summary["pi"])
            all_pi.append(whole_arm_pi)
            ax.axhline(
                whole_arm_pi,
                color="#444444",
                linewidth=1.35,
                linestyle="--",
                alpha=0.82,
                label="π background rate on 3R",
            )
        if not single_panel:
            ax.set_title(title, loc="left", fontsize=11, fontweight="semibold")
        ax.set_ylabel("Nucleotide diversity (π)")
        ax.grid(True, color="#dddddd", linewidth=0.6, alpha=0.8)
        legend_location = "lower left" if whole_arm is not None else "upper right"
        ax.legend(
            frameon=False,
            ncol=min(2, len(group_styles)),
            fontsize=8.5,
            loc=legend_location,
        )

        plot_config = config.get("plot", {})
        if "inversion_start_1based_inclusive" in plot_config:
            inversion_start = float(plot_config["inversion_start_1based_inclusive"]) / 1e6
            inversion_end = float(plot_config["inversion_end_1based_inclusive"]) / 1e6
            ax.axvspan(inversion_start, inversion_end, color="#777777", alpha=0.055, zorder=0)
            ax.axvline(inversion_start, color="#555555", linewidth=0.9, linestyle="--", alpha=0.8)
            ax.axvline(inversion_end, color="#555555", linewidth=0.9, linestyle="--", alpha=0.8)

    y_max = max(all_pi) * 1.08
    axes[0].set_ylim(0, y_max)
    axes[0].set_xlim(
        float(config["coordinates"]["source_start"]) / 1e6,
        float(config["coordinates"]["source_end"]) / 1e6,
    )
    plot_config = config.get("plot", {})
    if "inversion_start_1based_inclusive" in plot_config:
        center = (
            float(plot_config["inversion_start_1based_inclusive"])
            + float(plot_config["inversion_end_1based_inclusive"])
        ) / 2e6
        axes[0].text(
            center,
            0.965,
            r"$\mathit{In(3R)P}$"
            if str(plot_config.get("inversion_label", "inversion")) == "In(3R)P"
            else str(plot_config.get("inversion_label", "inversion")),
            transform=axes[0].get_xaxis_transform(),
            ha="center",
            va="top",
            fontsize=8.5,
            color="#444444",
        )
    axes[-1].set_xlabel("Position (Mb)")
    population_prefix = (
        f"{POPULATION_LABEL[args.population_id]}: " if args.population_id is not None else ""
    )
    fig.suptitle(
        f"{population_prefix}"
        r"$\mathit{D.\ melanogaster}$ $\mathit{In(3R)P}$ empirical nucleotide diversity "
        "in 100-kb windows",
        fontsize=13,
        y=0.995,
    )
    footnote = "Aggregate pairwise-complete π; N treated as missing."
    if whole_arm is not None:
        footnote += " Dashed horizontal line shows pooled whole-3R aggregate π."
    if any_failed:
        footnote += " Dotted × series fail the 0.5 callable-pair threshold."
    if not args.hide_footnote:
        fig.text(
            0.5,
            0.01,
            footnote,
            ha="center",
            fontsize=8.5,
            color="#444444",
        )
    bottom_margin = 0.01 if args.hide_footnote else 0.035
    fig.tight_layout(rect=(0, bottom_margin, 1, 0.975))

    png = output_dir / f"{args.prefix}.png"
    pdf = output_dir / f"{args.prefix}.pdf"
    fig.savefig(png, dpi=220, bbox_inches="tight")
    fig.savefig(pdf, bbox_inches="tight")
    plt.close(fig)
    print(f"Wrote {png}")
    print(f"Wrote {pdf}")


if __name__ == "__main__":
    main()
