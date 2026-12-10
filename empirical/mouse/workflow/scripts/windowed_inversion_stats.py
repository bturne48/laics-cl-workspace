#!/usr/bin/env python3
"""Calculate breakpoint-anchored population-genetic statistics for inversions."""

from __future__ import annotations

import argparse
import csv
import json
import platform
from collections import Counter
from itertools import combinations
from pathlib import Path

import allel
import numpy as np
import pandas as pd


GENOTYPE_LABELS = {
    "std/std": "ST-ST",
    "std/inv": "INV-ST",
    "inv/std": "INV-ST",
    "inv/inv": "INV-INV",
}
GENOTYPE_ORDER = ("ST-ST", "INV-ST", "INV-INV")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--vcf", required=True)
    parser.add_argument("--genotypes", required=True)
    parser.add_argument("--inversions", required=True)
    parser.add_argument("--inversion", required=True)
    parser.add_argument("--window-size", type=int, default=5000)
    parser.add_argument("--flank-bp", type=int, default=0)
    parser.add_argument("--tajima-min-sites", type=int, default=3)
    parser.add_argument("--within-output", required=True)
    parser.add_argument("--pairwise-output", required=True)
    parser.add_argument("--metadata-output", required=True)
    return parser.parse_args()


def read_tsv(path: str) -> list[dict[str, str]]:
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def finite_sum(values: np.ndarray) -> float:
    values = np.asarray(values, dtype=float)
    if not np.any(np.isfinite(values)):
        return np.nan
    return float(np.nansum(values))


def as_float(value: float) -> float:
    value = float(value)
    return value if np.isfinite(value) else np.nan


def make_windows(start: int, stop: int, size: int) -> np.ndarray:
    if size <= 0:
        raise ValueError("window size must be positive")
    starts = np.arange(start, stop + 1, size, dtype=np.int64)
    stops = np.minimum(starts + size - 1, stop)
    return np.column_stack([starts, stops])


def make_breakpoint_anchored_windows(
    analysis_start: int,
    interval_start: int,
    interval_stop: int,
    analysis_stop: int,
    size: int,
) -> np.ndarray:
    """Tile flanks and inversion separately so no window crosses a breakpoint."""
    segments = []
    if analysis_start < interval_start:
        segments.append(make_windows(analysis_start, interval_start - 1, size))
    segments.append(make_windows(interval_start, interval_stop, size))
    if interval_stop < analysis_stop:
        segments.append(make_windows(interval_stop + 1, analysis_stop, size))
    return np.concatenate(segments, axis=0)


def windowed_mean(pos: np.ndarray, values: np.ndarray, windows: np.ndarray):
    return allel.windowed_statistic(
        pos,
        values,
        statistic=lambda x: float(np.nanmean(x))
        if np.any(np.isfinite(x))
        else np.nan,
        windows=windows,
        fill=np.nan,
    )


def windowed_sum(pos: np.ndarray, values: np.ndarray, windows: np.ndarray):
    return allel.windowed_statistic(
        pos,
        values,
        statistic=finite_sum,
        windows=windows,
        fill=np.nan,
    )


def main() -> None:
    args = parse_args()
    inversion_rows = read_tsv(args.inversions)
    matching_intervals = [r for r in inversion_rows if r["inversion"] == args.inversion]
    if len(matching_intervals) != 1:
        raise ValueError(
            f"expected exactly one interval for {args.inversion}, found {len(matching_intervals)}"
        )
    interval = matching_intervals[0]
    contig = interval["contig"]
    interval_start = int(interval["start_1based"])
    interval_stop = int(interval["end_1based"])
    if args.flank_bp < 0:
        raise ValueError("flank size cannot be negative")
    analysis_start = max(1, interval_start - args.flank_bp)
    analysis_stop = interval_stop + args.flank_bp
    windows = make_breakpoint_anchored_windows(
        analysis_start,
        interval_start,
        interval_stop,
        analysis_stop,
        args.window_size,
    )

    genotype_rows = [
        row for row in read_tsv(args.genotypes) if row["Locus"] == args.inversion
    ]
    if not genotype_rows:
        raise ValueError(f"no published genotypes found for {args.inversion}")

    sample_rows: dict[str, dict[str, str]] = {}
    for row in genotype_rows:
        sample = row["Sample"]
        if sample in sample_rows:
            raise ValueError(f"duplicate published genotype for {sample} at {args.inversion}")
        raw_genotype = row["Genotype"].lower()
        if raw_genotype not in GENOTYPE_LABELS:
            raise ValueError(f"unsupported genotype label {raw_genotype!r} for {sample}")
        sample_rows[sample] = {
            "sample": sample,
            "population": row["Population"],
            "genotype": GENOTYPE_LABELS[raw_genotype],
        }

    callset = allel.read_vcf(
        args.vcf,
        fields=["samples", "variants/CHROM", "variants/POS", "calldata/GT"],
        alt_number=1,
    )
    if callset is None:
        raise ValueError(f"VCF contains no variants: {args.vcf}")
    required_fields = ("samples", "variants/CHROM", "variants/POS", "calldata/GT")
    missing_fields = [field for field in required_fields if field not in callset]
    if missing_fields:
        raise ValueError(f"VCF is missing required fields: {', '.join(missing_fields)}")

    vcf_samples = [str(sample) for sample in callset["samples"]]
    sample_index = {sample: i for i, sample in enumerate(vcf_samples)}
    missing_samples = sorted(set(sample_rows) - set(sample_index))
    if missing_samples:
        raise ValueError(
            "published-genotype samples missing from VCF: " + ", ".join(missing_samples)
        )

    chrom = np.asarray(callset["variants/CHROM"]).astype(str)
    pos = np.asarray(callset["variants/POS"], dtype=np.int64)
    keep_variants = (
        (chrom == contig) & (pos >= analysis_start) & (pos <= analysis_stop)
    )
    if not np.any(keep_variants):
        raise ValueError(
            f"VCF contains no variants in {contig}:{analysis_start}-{analysis_stop}"
        )
    pos = pos[keep_variants]
    gt = allel.GenotypeArray(callset["calldata/GT"][keep_variants])
    if np.any(np.diff(pos) < 0):
        raise ValueError("VCF positions are not sorted")

    populations = sorted({row["population"] for row in sample_rows.values()})
    scopes = ["all", *populations]
    within_rows: list[dict[str, object]] = []
    pairwise_rows: list[dict[str, object]] = []

    groups: dict[tuple[str, str], list[str]] = {}
    for scope in scopes:
        for genotype in GENOTYPE_ORDER:
            groups[(scope, genotype)] = sorted(
                row["sample"]
                for row in sample_rows.values()
                if row["genotype"] == genotype
                and (scope == "all" or row["population"] == scope)
            )

    allele_counts: dict[tuple[str, str], allel.AlleleCountsArray] = {}
    for scope in scopes:
        for genotype in GENOTYPE_ORDER:
            samples = groups[(scope, genotype)]
            if not samples:
                continue
            indices = [sample_index[sample] for sample in samples]
            group_gt = gt[:, indices]
            ac = group_gt.count_alleles(max_allele=1)
            allele_counts[(scope, genotype)] = ac

            pi, used_windows, n_bases, variant_counts = allel.windowed_diversity(
                pos, ac, windows=windows, fill=np.nan
            )
            if len(samples) >= 2:
                tajima_d, tajima_windows, _ = allel.windowed_tajima_d(
                    pos,
                    ac,
                    windows=windows,
                    min_sites=args.tajima_min_sites,
                )
                if not np.array_equal(used_windows, tajima_windows):
                    raise RuntimeError("window mismatch while calculating Tajima's D")
            else:
                tajima_d = np.full(len(windows), np.nan)

            observed_het = allel.heterozygosity_observed(group_gt, fill=np.nan)
            het_by_window, _, _ = windowed_mean(pos, observed_het, windows)
            missing_rate = group_gt.is_missing().mean(axis=1)
            missing_by_window, _, _ = windowed_mean(pos, missing_rate, windows)
            called_chromosomes = np.asarray(ac.sum(axis=1), dtype=float)
            called_by_window, _, _ = windowed_mean(pos, called_chromosomes, windows)
            segregating = np.asarray(ac.is_segregating(), dtype=float)
            segregating_by_window, _, _ = windowed_sum(pos, segregating, windows)

            for i, (window_start, window_stop) in enumerate(used_windows):
                within_rows.append(
                    {
                        "inversion": args.inversion,
                        "contig": contig,
                        "scope": scope,
                        "genotype": genotype,
                        "n_samples": len(samples),
                        "window_start": int(window_start),
                        "window_end": int(window_stop),
                        "window_mid": (int(window_start) + int(window_stop)) / 2,
                        "n_bases": int(n_bases[i]),
                        "variant_sites": int(variant_counts[i]),
                        "segregating_sites": int(segregating_by_window[i])
                        if np.isfinite(segregating_by_window[i])
                        else 0,
                        "mean_called_chromosomes": as_float(called_by_window[i]),
                        "mean_missing_genotype_rate": as_float(missing_by_window[i]),
                        "pi": as_float(pi[i]),
                        "tajima_d": as_float(tajima_d[i]),
                        "observed_heterozygosity": as_float(het_by_window[i]),
                    }
                )

    for scope in scopes:
        for genotype_a, genotype_b in combinations(GENOTYPE_ORDER, 2):
            key_a = (scope, genotype_a)
            key_b = (scope, genotype_b)
            if key_a not in allele_counts or key_b not in allele_counts:
                continue
            ac_a = allele_counts[key_a]
            ac_b = allele_counts[key_b]
            dxy, used_windows, n_bases, variant_counts = allel.windowed_divergence(
                pos, ac_a, ac_b, windows=windows, fill=np.nan
            )
            fst_num, fst_den = allel.hudson_fst(ac_a, ac_b, fill=np.nan)
            fst_num_window, _, _ = windowed_sum(pos, fst_num, windows)
            fst_den_window, _, _ = windowed_sum(pos, fst_den, windows)
            with np.errstate(divide="ignore", invalid="ignore"):
                hudson_fst = fst_num_window / fst_den_window
            hudson_fst[~np.isfinite(hudson_fst)] = np.nan
            comparison_type = (
                "paper_matched"
                if {genotype_a, genotype_b} == {"ST-ST", "INV-INV"}
                else "exploratory"
            )
            for i, (window_start, window_stop) in enumerate(used_windows):
                pairwise_rows.append(
                    {
                        "inversion": args.inversion,
                        "contig": contig,
                        "scope": scope,
                        "group_a": genotype_a,
                        "group_b": genotype_b,
                        "comparison": f"{genotype_a}_vs_{genotype_b}",
                        "comparison_type": comparison_type,
                        "n_samples_a": len(groups[key_a]),
                        "n_samples_b": len(groups[key_b]),
                        "window_start": int(window_start),
                        "window_end": int(window_stop),
                        "window_mid": (int(window_start) + int(window_stop)) / 2,
                        "n_bases": int(n_bases[i]),
                        "variant_sites": int(variant_counts[i]),
                        "dxy": as_float(dxy[i]),
                        "hudson_fst": as_float(hudson_fst[i]),
                        "fst_numerator_sum": as_float(fst_num_window[i]),
                        "fst_denominator_sum": as_float(fst_den_window[i]),
                    }
                )

    within_path = Path(args.within_output)
    pairwise_path = Path(args.pairwise_output)
    metadata_path = Path(args.metadata_output)
    for path in (within_path, pairwise_path, metadata_path):
        path.parent.mkdir(parents=True, exist_ok=True)

    within_df = pd.DataFrame(within_rows)
    pairwise_df = pd.DataFrame(pairwise_rows)
    within_df.to_csv(within_path, sep="\t", index=False, na_rep="NA")
    pairwise_df.to_csv(pairwise_path, sep="\t", index=False, na_rep="NA")

    genotype_counts = Counter(row["genotype"] for row in sample_rows.values())
    metadata = {
        "inversion": args.inversion,
        "contig": contig,
        "interval_start_1based": interval_start,
        "interval_end_1based": interval_stop,
        "analysis_start_1based": analysis_start,
        "analysis_end_1based": analysis_stop,
        "flank_bp_per_side": args.flank_bp,
        "window_size_bp": args.window_size,
        "window_anchor": "published inversion breakpoints; no window crosses a breakpoint",
        "n_windows": int(len(windows)),
        "n_vcf_samples": len(vcf_samples),
        "n_published_genotype_samples": len(sample_rows),
        "n_variants_in_interval": int(len(pos)),
        "genotype_counts": {
            genotype: genotype_counts.get(genotype, 0) for genotype in GENOTYPE_ORDER
        },
        "populations": populations,
        "methods": {
            "pi": "scikit-allel windowed_diversity; physical-window denominator; no accessibility mask",
            "tajima_d": f"scikit-allel windowed_tajima_d; min_sites={args.tajima_min_sites}",
            "observed_heterozygosity": "mean scikit-allel heterozygosity_observed across VCF variant sites per window",
            "dxy": "scikit-allel windowed_divergence",
            "fst": "Hudson FST; ratio of summed per-site numerator and denominator within each window",
        },
        "software": {
            "python": platform.python_version(),
            "scikit_allel": allel.__version__,
            "numpy": np.__version__,
            "pandas": pd.__version__,
        },
        "inputs": {
            "vcf": str(Path(args.vcf).resolve()),
            "published_genotypes": str(Path(args.genotypes).resolve()),
            "inversions": str(Path(args.inversions).resolve()),
        },
    }
    with metadata_path.open("w") as handle:
        json.dump(metadata, handle, indent=2, sort_keys=True)
        handle.write("\n")

    print(
        f"{args.inversion}: {len(pos):,} variants, {len(sample_rows)} published samples, "
        f"{len(windows)} breakpoint-anchored windows, {args.flank_bp:,}-bp flanks"
    )


if __name__ == "__main__":
    main()
