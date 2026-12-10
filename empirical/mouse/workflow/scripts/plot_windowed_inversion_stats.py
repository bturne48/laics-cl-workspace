#!/usr/bin/env python3
"""Plot pooled and population-stratified inversion window statistics."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


GENOTYPE_ORDER = ("ST-ST", "INV-ST", "INV-INV")
HOMOZYGOTE_ORDER = ("ST-ST", "INV-INV")
GENOTYPE_COLORS = {
    "ST-ST": "#3B6FB6",
    "INV-ST": "#E0A11A",
    "INV-INV": "#C7473A",
}
PAIR_COLORS = {
    "ST-ST_vs_INV-ST": "#6B8E23",
    "ST-ST_vs_INV-INV": "#6F4C9B",
    "INV-ST_vs_INV-INV": "#D17C2F",
}


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--within", required=True)
    parser.add_argument("--pairwise", required=True)
    parser.add_argument("--metadata", required=True)
    parser.add_argument("--smooth-windows", type=int, default=15)
    parser.add_argument("--tracks-png", required=True)
    parser.add_argument("--tracks-pdf", required=True)
    parser.add_argument("--population-tracks-prefix")
    parser.add_argument("--breakpoint-zooms-png", required=True)
    parser.add_argument("--breakpoint-zooms-pdf", required=True)
    parser.add_argument("--breakpoint-zoom-bp", type=int, default=250000)
    parser.add_argument("--distributions-png", required=True)
    parser.add_argument("--distributions-pdf", required=True)
    parser.add_argument("--populations-png", required=True)
    parser.add_argument("--populations-pdf", required=True)
    parser.add_argument("--all-genotypes-populations-png", required=True)
    parser.add_argument("--all-genotypes-populations-pdf", required=True)
    return parser.parse_args()


def finite(values) -> np.ndarray:
    values = np.asarray(values, dtype=float)
    return values[np.isfinite(values)]


def save_figure(fig: plt.Figure, png: str, pdf: str) -> None:
    Path(png).parent.mkdir(parents=True, exist_ok=True)
    Path(pdf).parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(png, dpi=220, bbox_inches="tight")
    fig.savefig(pdf, bbox_inches="tight")
    plt.close(fig)


def format_genomic_axis(
    ax: plt.Axes,
    interval_start: int,
    interval_stop: int,
    analysis_start: int,
    analysis_stop: int,
    coordinate_origin: int | None = None,
) -> None:
    if coordinate_origin is None:
        coordinate_origin = interval_start
    ax.set_xlim(
        (analysis_start - coordinate_origin) / 1e6,
        (analysis_stop - coordinate_origin + 1) / 1e6,
    )
    ax.axvline(
        (interval_start - coordinate_origin) / 1e6,
        color="#222222",
        linewidth=0.8,
        linestyle=":",
        alpha=0.8,
    )
    ax.axvline(
        (interval_stop - coordinate_origin) / 1e6,
        color="#222222",
        linewidth=0.8,
        linestyle=":",
        alpha=0.8,
    )
    ax.grid(axis="y", color="#D9D9D9", linewidth=0.6, alpha=0.7)
    ax.spines[["top", "right"]].set_visible(False)


def plot_window_series(
    ax: plt.Axes,
    frame: pd.DataFrame,
    value: str,
    interval_start: int,
    color: str,
    label: str,
    smooth_windows: int,
    linestyle: str = "-",
) -> None:
    frame = frame.sort_values("window_mid")
    x = (frame["window_mid"].to_numpy(dtype=float) - interval_start) / 1e6
    y = pd.to_numeric(frame[value], errors="coerce").to_numpy(dtype=float)
    if smooth_windows <= 1:
        ax.plot(
            x,
            y,
            color=color,
            linewidth=0.8,
            alpha=0.85,
            label=label,
            linestyle=linestyle,
        )
        return
    ax.plot(x, y, color=color, linewidth=0.55, alpha=0.22, linestyle=linestyle)
    smooth = (
        pd.Series(y)
        .rolling(smooth_windows, center=True, min_periods=max(3, smooth_windows // 3))
        .median()
        .to_numpy()
    )
    ax.plot(x, smooth, color=color, linewidth=1.55, label=label, linestyle=linestyle)


def draw_violin(
    ax: plt.Axes,
    data: list[np.ndarray],
    labels: list[str],
    colors: list[str],
    ylabel: str,
) -> None:
    valid = [(values, label, color) for values, label, color in zip(data, labels, colors) if len(values)]
    if not valid:
        ax.text(0.5, 0.5, "No finite windows", ha="center", va="center", transform=ax.transAxes)
        ax.set_ylabel(ylabel)
        return
    values, used_labels, used_colors = zip(*valid)
    positions = np.arange(1, len(values) + 1)
    parts = ax.violinplot(values, positions=positions, showextrema=False, widths=0.82)
    for body, color in zip(parts["bodies"], used_colors):
        body.set_facecolor(color)
        body.set_edgecolor(color)
        body.set_alpha(0.55)
    means = [float(np.mean(v)) for v in values]
    ax.scatter(positions, means, color="black", s=18, zorder=3)
    ax.set_xticks(positions, used_labels, rotation=25, ha="right")
    ax.set_ylabel(ylabel)
    ax.grid(axis="y", color="#D9D9D9", linewidth=0.6, alpha=0.7)
    ax.spines[["top", "right"]].set_visible(False)


def main() -> None:
    args = parse_args()
    within = pd.read_csv(args.within, sep="\t", na_values=["NA"])
    pairwise = pd.read_csv(args.pairwise, sep="\t", na_values=["NA"])
    with open(args.metadata) as handle:
        metadata = json.load(handle)

    inversion = metadata["inversion"]
    interval_start = int(metadata["interval_start_1based"])
    interval_stop = int(metadata["interval_end_1based"])
    analysis_start = int(metadata.get("analysis_start_1based", interval_start))
    analysis_stop = int(metadata.get("analysis_end_1based", interval_stop))
    flank_bp = int(metadata.get("flank_bp_per_side", 0))
    if flank_bp and flank_bp % 1_000_000 == 0:
        flank_label = f"; {flank_bp // 1_000_000}-Mb flanks"
    elif flank_bp:
        flank_label = f"; {flank_bp // 1000}-kb flanks"
    else:
        flank_label = ""
    pooled = within[within["scope"] == "all"].copy()
    pooled_pairs = pairwise[pairwise["scope"] == "all"].copy()

    fig, axes = plt.subplots(5, 1, figsize=(11.5, 13), sharex=True)
    within_metrics = [
        ("pi", "Nucleotide diversity, π"),
        ("tajima_d", "Tajima's D"),
        ("observed_heterozygosity", "Observed SNP heterozygosity"),
    ]
    for ax, (metric, ylabel) in zip(axes[:3], within_metrics):
        for genotype in GENOTYPE_ORDER:
            subset = pooled[pooled["genotype"] == genotype]
            if subset.empty:
                continue
            n_samples = int(subset["n_samples"].iloc[0])
            plot_window_series(
                ax,
                subset,
                metric,
                interval_start,
                GENOTYPE_COLORS[genotype],
                f"{genotype} (n={n_samples})",
                args.smooth_windows,
            )
        ax.set_ylabel(ylabel)
        format_genomic_axis(
            ax, interval_start, interval_stop, analysis_start, analysis_stop
        )
        ax.legend(frameon=False, ncol=3, fontsize=8, loc="upper right")

    for ax, metric, ylabel in (
        (axes[3], "dxy", "Divergence, dXY"),
        (axes[4], "hudson_fst", "Hudson FST"),
    ):
        for comparison, subset in pooled_pairs.groupby("comparison", sort=False):
            is_primary = subset["comparison_type"].iloc[0] == "paper_matched"
            label = comparison.replace("_vs_", " vs ")
            if is_primary:
                label += " (paper-matched)"
            plot_window_series(
                ax,
                subset,
                metric,
                interval_start,
                PAIR_COLORS.get(comparison, "#555555"),
                label,
                args.smooth_windows,
                linestyle="-" if is_primary else "--",
            )
        ax.set_ylabel(ylabel)
        format_genomic_axis(
            ax, interval_start, interval_stop, analysis_start, analysis_stop
        )
        ax.legend(frameon=False, fontsize=8, loc="upper right")
    axes[4].axhline(0, color="#777777", linewidth=0.7, linestyle=":")
    axes[-1].set_xlabel("Position from published inversion start (Mb)")
    fig.suptitle(
        f"{inversion}: breakpoint-anchored 5-kb window statistics{flank_label}\n"
        f"thin lines = individual windows; thick lines = {args.smooth_windows}-window rolling median",
        y=0.995,
    )
    fig.tight_layout(rect=(0, 0, 1, 0.975))
    save_figure(fig, args.tracks_png, args.tracks_pdf)

    if args.population_tracks_prefix:
        for population in metadata["populations"]:
            population_within = within[within["scope"] == population].copy()
            population_pairs = pairwise[pairwise["scope"] == population].copy()
            fig, axes = plt.subplots(5, 1, figsize=(11.5, 13), sharex=True)

            # The primary population tracks follow Howell et al.'s inversion
            # analysis: diversity summaries use only the two homozygous
            # arrangement classes. INV-ST rows remain in the exploratory
            # outputs and the explicitly all-genotype figure below.
            for ax, (metric, ylabel) in zip(axes[:3], within_metrics):
                for genotype in HOMOZYGOTE_ORDER:
                    subset = population_within[
                        population_within["genotype"] == genotype
                    ]
                    if subset.empty or not np.any(
                        np.isfinite(pd.to_numeric(subset[metric], errors="coerce"))
                    ):
                        continue
                    n_samples = int(subset["n_samples"].iloc[0])
                    plot_window_series(
                        ax,
                        subset,
                        metric,
                        0,
                        GENOTYPE_COLORS[genotype],
                        f"{genotype} (n={n_samples})",
                        1,
                    )
                ax.set_ylabel(ylabel)
                format_genomic_axis(
                    ax,
                    interval_start,
                    interval_stop,
                    analysis_start,
                    analysis_stop,
                    coordinate_origin=0,
                )
                ax.legend(frameon=False, ncol=3, fontsize=8, loc="upper right")

            for ax, metric, ylabel in (
                (axes[3], "dxy", "Divergence, dXY"),
                (axes[4], "hudson_fst", "Hudson FST"),
            ):
                for comparison, subset in population_pairs.groupby(
                    "comparison", sort=False
                ):
                    if comparison != "ST-ST_vs_INV-INV":
                        continue
                    if not np.any(
                        np.isfinite(pd.to_numeric(subset[metric], errors="coerce"))
                    ):
                        continue
                    is_primary = (
                        subset["comparison_type"].iloc[0] == "paper_matched"
                    )
                    label = comparison.replace("_vs_", " vs ")
                    plot_window_series(
                        ax,
                        subset,
                        metric,
                        0,
                        PAIR_COLORS.get(comparison, "#555555"),
                        label,
                        1,
                        linestyle="-" if is_primary else "--",
                    )
                ax.set_ylabel(ylabel)
                format_genomic_axis(
                    ax,
                    interval_start,
                    interval_stop,
                    analysis_start,
                    analysis_stop,
                    coordinate_origin=0,
                )
                ax.legend(frameon=False, fontsize=8, loc="upper right")
            axes[4].axhline(0, color="#777777", linewidth=0.7, linestyle=":")
            axes[-1].set_xlabel("Genomic position (Mb)")
            fig.suptitle(
                f"{inversion}: {population.replace('_', ' ').title()} 5-kb window statistics{flank_label}",
                y=0.995,
            )
            fig.tight_layout(rect=(0, 0, 1, 0.975))
            save_figure(
                fig,
                f"{args.population_tracks_prefix}.{population}.png",
                f"{args.population_tracks_prefix}.{population}.pdf",
            )

    # The inversion is much wider than the local breakpoint neighborhoods, so
    # retain a dedicated view around each breakpoint in addition to the full
    # inversion-plus-flanks overview.
    zoom_mb = args.breakpoint_zoom_bp / 1e6
    inversion_length_mb = (interval_stop - interval_start + 1) / 1e6
    fig, axes = plt.subplots(5, 2, figsize=(15, 14), sharex="col")
    zoom_metrics = within_metrics + [
        ("dxy", "Divergence, dXY"),
        ("hudson_fst", "Hudson FST"),
    ]
    for row_index, (metric, ylabel) in enumerate(zoom_metrics):
        for column_index, breakpoint_mb in enumerate((0.0, inversion_length_mb)):
            ax = axes[row_index, column_index]
            if row_index < 3:
                for genotype in GENOTYPE_ORDER:
                    subset = pooled[pooled["genotype"] == genotype]
                    if subset.empty:
                        continue
                    n_samples = int(subset["n_samples"].iloc[0])
                    plot_window_series(
                        ax,
                        subset,
                        metric,
                        interval_start,
                        GENOTYPE_COLORS[genotype],
                        f"{genotype} (n={n_samples})",
                        args.smooth_windows,
                    )
            else:
                for comparison, subset in pooled_pairs.groupby("comparison", sort=False):
                    is_primary = subset["comparison_type"].iloc[0] == "paper_matched"
                    label = comparison.replace("_vs_", " vs ")
                    if is_primary:
                        label += " (paper-matched)"
                    plot_window_series(
                        ax,
                        subset,
                        metric,
                        interval_start,
                        PAIR_COLORS.get(comparison, "#555555"),
                        label,
                        args.smooth_windows,
                        linestyle="-" if is_primary else "--",
                    )
            format_genomic_axis(
                ax, interval_start, interval_stop, analysis_start, analysis_stop
            )
            ax.set_xlim(breakpoint_mb - zoom_mb, breakpoint_mb + zoom_mb)
            ax.set_ylabel(ylabel)
            ax.legend(frameon=False, fontsize=7, loc="upper right")
            if row_index == 0:
                ax.set_title(
                    "Published left breakpoint"
                    if column_index == 0
                    else "Published right breakpoint"
                )
    for ax in axes[-1]:
        ax.set_xlabel("Position from published inversion start (Mb)")
    fig.suptitle(
        f"{inversion}: ±{args.breakpoint_zoom_bp // 1000}-kb breakpoint views\n"
        f"thin lines = individual windows; thick lines = {args.smooth_windows}-window rolling median",
        y=0.995,
    )
    fig.tight_layout(rect=(0, 0, 1, 0.975))
    save_figure(fig, args.breakpoint_zooms_png, args.breakpoint_zooms_pdf)

    fig, axes = plt.subplots(2, 3, figsize=(13, 8.5))
    for ax, (metric, ylabel) in zip(axes.flat[:3], within_metrics):
        datasets = []
        labels = []
        colors = []
        for genotype in GENOTYPE_ORDER:
            subset = pooled[pooled["genotype"] == genotype]
            n_samples = int(subset["n_samples"].iloc[0]) if not subset.empty else 0
            datasets.append(finite(pd.to_numeric(subset[metric], errors="coerce")))
            labels.append(f"{genotype}\n(n={n_samples})")
            colors.append(GENOTYPE_COLORS[genotype])
        draw_violin(ax, datasets, labels, colors, ylabel)

    comparisons = list(dict.fromkeys(pooled_pairs["comparison"].tolist()))
    for ax, metric, ylabel in (
        (axes.flat[3], "dxy", "Divergence, dXY"),
        (axes.flat[4], "hudson_fst", "Hudson FST"),
    ):
        datasets = []
        labels = []
        colors = []
        for comparison in comparisons:
            subset = pooled_pairs[pooled_pairs["comparison"] == comparison]
            datasets.append(finite(pd.to_numeric(subset[metric], errors="coerce")))
            labels.append(comparison.replace("_vs_", "\nvs\n"))
            colors.append(PAIR_COLORS.get(comparison, "#777777"))
        draw_violin(ax, datasets, labels, colors, ylabel)

    missing_data = []
    missing_labels = []
    missing_colors = []
    for genotype in GENOTYPE_ORDER:
        subset = pooled[pooled["genotype"] == genotype]
        missing_data.append(
            finite(pd.to_numeric(subset["mean_missing_genotype_rate"], errors="coerce"))
        )
        missing_labels.append(genotype)
        missing_colors.append(GENOTYPE_COLORS[genotype])
    draw_violin(
        axes.flat[5],
        missing_data,
        missing_labels,
        missing_colors,
        "Mean missing-genotype rate",
    )
    fig.suptitle(
        f"{inversion}: distributions across breakpoint-anchored 5-kb windows{flank_label}"
    )
    fig.tight_layout(rect=(0, 0, 1, 0.96))
    save_figure(fig, args.distributions_png, args.distributions_pdf)

    populations = metadata["populations"]
    fig, axes = plt.subplots(
        len(populations), 3, figsize=(14, 3.4 * len(populations)), sharex=True, squeeze=False
    )
    for row_index, population in enumerate(populations):
        pop_within = within[within["scope"] == population]
        pop_pairs = pairwise[
            (pairwise["scope"] == population)
            & (pairwise["comparison_type"] == "paper_matched")
        ]
        pi_ax, dxy_ax, tajima_ax = axes[row_index]
        for genotype in ("ST-ST", "INV-INV"):
            subset = pop_within[pop_within["genotype"] == genotype]
            if subset.empty:
                continue
            n_samples = int(subset["n_samples"].iloc[0])
            for ax, metric in ((pi_ax, "pi"), (tajima_ax, "tajima_d")):
                if not np.any(np.isfinite(pd.to_numeric(subset[metric], errors="coerce"))):
                    continue
                plot_window_series(
                    ax,
                    subset,
                    metric,
                    interval_start,
                    GENOTYPE_COLORS[genotype],
                    f"{genotype} (n={n_samples})",
                    args.smooth_windows,
                )
        if not pop_pairs.empty:
            plot_window_series(
                dxy_ax,
                pop_pairs,
                "dxy",
                interval_start,
                PAIR_COLORS["ST-ST_vs_INV-INV"],
                "ST-ST vs INV-INV",
                args.smooth_windows,
            )
        for ax, ylabel in (
            (pi_ax, "π"),
            (dxy_ax, "dXY"),
            (tajima_ax, "Tajima's D"),
        ):
            format_genomic_axis(
                ax, interval_start, interval_stop, analysis_start, analysis_stop
            )
            ax.set_ylabel(ylabel)
            ax.legend(frameon=False, fontsize=7, loc="upper right")
        pi_ax.text(
            0.015,
            0.96,
            population.replace("_", " ").title(),
            va="top",
            ha="left",
            transform=pi_ax.transAxes,
            fontsize=11,
            fontweight="bold",
            bbox={"facecolor": "white", "edgecolor": "none", "alpha": 0.8, "pad": 2},
        )
    axes[0, 0].set_title("Within-arrangement diversity")
    axes[0, 1].set_title("Between-arrangement divergence")
    axes[0, 2].set_title("Within-arrangement Tajima's D (extension)")
    for ax in axes[-1]:
        ax.set_xlabel("Position from inversion start (Mb)")
    fig.suptitle(
        f"{inversion}: paper-matched homozygote comparisons by population{flank_label}\n"
        "INV-ST individuals excluded",
        y=0.995,
    )
    fig.tight_layout(rect=(0, 0, 1, 0.965))
    save_figure(fig, args.populations_png, args.populations_pdf)

    fig, axes = plt.subplots(
        len(populations), 3, figsize=(14, 3.4 * len(populations)), sharex=True, squeeze=False
    )
    population_metrics = (
        ("pi", "π", "Nucleotide diversity"),
        ("tajima_d", "Tajima's D", "Tajima's D"),
        (
            "observed_heterozygosity",
            "Observed SNP heterozygosity",
            "Observed SNP heterozygosity",
        ),
    )
    for row_index, population in enumerate(populations):
        pop_within = within[within["scope"] == population]
        for column_index, (metric, ylabel, title) in enumerate(population_metrics):
            ax = axes[row_index, column_index]
            for genotype in GENOTYPE_ORDER:
                subset = pop_within[pop_within["genotype"] == genotype]
                if subset.empty or not np.any(
                    np.isfinite(pd.to_numeric(subset[metric], errors="coerce"))
                ):
                    continue
                n_samples = int(subset["n_samples"].iloc[0])
                plot_window_series(
                    ax,
                    subset,
                    metric,
                    interval_start,
                    GENOTYPE_COLORS[genotype],
                    f"{genotype} (n={n_samples})",
                    args.smooth_windows,
                )
            format_genomic_axis(
                ax, interval_start, interval_stop, analysis_start, analysis_stop
            )
            ax.set_ylabel(ylabel)
            ax.legend(frameon=False, fontsize=7, loc="upper right")
            if row_index == 0:
                ax.set_title(title)
        axes[row_index, 0].text(
            0.015,
            0.96,
            population.replace("_", " ").title(),
            va="top",
            ha="left",
            transform=axes[row_index, 0].transAxes,
            fontsize=11,
            fontweight="bold",
            bbox={"facecolor": "white", "edgecolor": "none", "alpha": 0.8, "pad": 2},
        )
    for ax in axes[-1]:
        ax.set_xlabel("Position from inversion start (Mb)")
    fig.suptitle(
        f"{inversion}: all three published inversion-genotype classes by population{flank_label}",
        y=0.995,
    )
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    save_figure(
        fig,
        args.all_genotypes_populations_png,
        args.all_genotypes_populations_pdf,
    )


if __name__ == "__main__":
    main()
