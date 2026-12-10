#!/usr/bin/env python3
"""Estimate mean empirical LD decay without materializing every SNP pair.

The statistic is squared Pearson correlation between unphased diploid alternate-
allele dosages, matching PLINK 1.9's default --r2 statistic. Within every
physical-distance bin, all pairs are used when feasible; otherwise, pairs are
sampled uniformly without replacement from the complete set of eligible pairs.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
from pathlib import Path

import allel
import numpy as np


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--vcf", required=True)
    parser.add_argument("--sample-manifest", required=True)
    parser.add_argument("--sample-column", default="Sample")
    parser.add_argument("--population-column", default="Population")
    parser.add_argument(
        "--populations",
        help="Comma-separated population order; default is manifest order",
    )
    parser.add_argument("--max-distance-bp", type=int, default=1_000_000)
    parser.add_argument("--bin-size-bp", type=int, default=10_000)
    parser.add_argument("--pairs-per-bin", type=int, default=50_000)
    parser.add_argument(
        "--min-mac",
        type=int,
        default=1,
        help="Inclusive minimum minor-allele count after population subsetting",
    )
    parser.add_argument("--seed", type=int, default=20261113)
    parser.add_argument("--output", required=True)
    parser.add_argument("--metadata-output", required=True)
    return parser.parse_args()


def read_sample_manifest(
    path: str, sample_column: str, population_column: str
) -> tuple[list[str], dict[str, list[str]]]:
    with open(path, newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if not reader.fieldnames:
            raise ValueError(f"empty sample manifest: {path}")
        missing = {sample_column, population_column} - set(reader.fieldnames)
        if missing:
            raise ValueError(
                f"sample manifest lacks required column(s): {', '.join(sorted(missing))}"
            )
        population_order: list[str] = []
        samples_by_population: dict[str, list[str]] = {}
        sample_population: dict[str, str] = {}
        for row in reader:
            sample = row[sample_column].strip()
            population = row[population_column].strip()
            if not sample or not population:
                continue
            previous = sample_population.get(sample)
            if previous is not None and previous != population:
                raise ValueError(
                    f"sample {sample} is assigned to both {previous} and {population}"
                )
            if previous is not None:
                continue
            sample_population[sample] = population
            if population not in samples_by_population:
                population_order.append(population)
                samples_by_population[population] = []
            samples_by_population[population].append(sample)
    if not sample_population:
        raise ValueError("sample manifest contains no usable sample assignments")
    return population_order, samples_by_population


def choose_pair_ranks(total: int, target: int, rng: np.random.Generator) -> np.ndarray:
    if total <= target:
        return np.arange(total, dtype=np.int64)
    return rng.choice(total, size=target, replace=False, shuffle=False)


def pair_indices_for_bin(
    positions_by_contig: list[np.ndarray],
    distance_start: int,
    distance_end: int,
    target: int,
    rng: np.random.Generator,
) -> tuple[int, list[tuple[int, np.ndarray, np.ndarray]]]:
    """Uniformly select global within-contig pair ranks for one distance bin."""
    maps: list[tuple[np.ndarray, np.ndarray, np.ndarray, int]] = []
    totals: list[int] = []
    for positions in positions_by_contig:
        lower = np.searchsorted(
            positions, positions + distance_start, side="left"
        ).astype(np.int64, copy=False)
        upper = np.searchsorted(
            positions, positions + distance_end, side="right"
        ).astype(np.int64, copy=False)
        counts = np.maximum(upper - lower, 0)
        cumulative = np.cumsum(counts, dtype=np.int64)
        total = int(cumulative[-1]) if len(cumulative) else 0
        maps.append((lower, upper, cumulative, total))
        totals.append(total)

    total_pairs = int(sum(totals))
    if total_pairs == 0:
        return 0, []

    global_ranks = choose_pair_ranks(total_pairs, target, rng)
    contig_ends = np.cumsum(totals, dtype=np.int64)
    contig_ids = np.searchsorted(contig_ends, global_ranks, side="right")
    selected: list[tuple[int, np.ndarray, np.ndarray]] = []
    for contig_id in np.unique(contig_ids):
        mask = contig_ids == contig_id
        prior_contig_pairs = int(contig_ends[contig_id - 1]) if contig_id else 0
        local_ranks = global_ranks[mask] - prior_contig_pairs
        lower, _upper, cumulative, _total = maps[int(contig_id)]
        first_indices = np.searchsorted(cumulative, local_ranks, side="right")
        prior_site_pairs = np.where(
            first_indices == 0, 0, cumulative[first_indices - 1]
        )
        offsets = local_ranks - prior_site_pairs
        second_indices = lower[first_indices] + offsets
        selected.append(
            (
                int(contig_id),
                first_indices.astype(np.int64, copy=False),
                second_indices.astype(np.int64, copy=False),
            )
        )
    return total_pairs, selected


def summarize_r2(
    dosage_by_contig: list[np.ndarray],
    selected: list[tuple[int, np.ndarray, np.ndarray]],
    batch_size: int = 10_000,
) -> tuple[int, float, float]:
    n = 0
    total = 0.0
    total_squared = 0.0
    for contig_id, first, second in selected:
        dosage = dosage_by_contig[contig_id]
        for start in range(0, len(first), batch_size):
            stop = min(start + batch_size, len(first))
            x = dosage[first[start:stop]].astype(np.float64, copy=False)
            y = dosage[second[start:stop]].astype(np.float64, copy=False)
            x -= x.mean(axis=1, keepdims=True)
            y -= y.mean(axis=1, keepdims=True)
            numerator = np.einsum("ij,ij->i", x, y)
            denominator = np.sqrt(
                np.einsum("ij,ij->i", x, x) * np.einsum("ij,ij->i", y, y)
            )
            valid = denominator > 0
            r2 = np.square(numerator[valid] / denominator[valid])
            n += int(len(r2))
            total += float(np.sum(r2, dtype=np.float64))
            total_squared += float(np.sum(np.square(r2), dtype=np.float64))
    if n == 0:
        return 0, math.nan, math.nan
    mean = total / n
    if n > 1:
        variance = max((total_squared - n * mean * mean) / (n - 1), 0.0)
        sd = math.sqrt(variance)
    else:
        sd = math.nan
    return n, mean, sd


def main() -> None:
    args = parse_args()
    if args.max_distance_bp <= 0 or args.bin_size_bp <= 0:
        raise ValueError("distance and bin sizes must be positive")
    if args.pairs_per_bin <= 0:
        raise ValueError("pairs-per-bin must be positive")
    if args.min_mac < 1:
        raise ValueError("min-mac must be at least one")

    manifest_order, samples_by_population = read_sample_manifest(
        args.sample_manifest, args.sample_column, args.population_column
    )
    if args.populations:
        populations = [item.strip() for item in args.populations.split(",") if item.strip()]
        unknown = set(populations) - set(samples_by_population)
        if unknown:
            raise ValueError(f"unknown requested population(s): {', '.join(sorted(unknown))}")
    else:
        populations = manifest_order

    requested_samples = [
        sample for population in populations for sample in samples_by_population[population]
    ]
    callset = allel.read_vcf(
        args.vcf,
        fields=["samples", "variants/CHROM", "variants/POS", "calldata/GT"],
        samples=requested_samples,
        alt_number=1,
    )
    if callset is None:
        raise ValueError(f"VCF contains no readable variants: {args.vcf}")
    vcf_samples = [str(item) for item in callset["samples"]]
    missing_samples = sorted(set(requested_samples) - set(vcf_samples))
    if missing_samples:
        raise ValueError(
            f"{len(missing_samples)} requested sample(s) absent from VCF: "
            + ", ".join(missing_samples[:10])
        )

    sample_index = {sample: index for index, sample in enumerate(vcf_samples)}
    chrom = np.asarray(callset["variants/CHROM"]).astype(str)
    positions = np.asarray(callset["variants/POS"], dtype=np.int64)
    genotypes = allel.GenotypeArray(callset["calldata/GT"])
    contigs = list(dict.fromkeys(chrom.tolist()))
    rng = np.random.default_rng(args.seed)
    rows: list[dict[str, object]] = []
    population_metadata: dict[str, object] = {}

    for population in populations:
        population_samples = samples_by_population[population]
        indices = [sample_index[sample] for sample in population_samples]
        pop_gt = genotypes.take(indices, axis=1)
        fully_called = pop_gt.is_called().all(axis=1)
        dosage = pop_gt.to_n_alt(fill=-1).astype(np.int16, copy=False)
        alt_count = dosage.sum(axis=1, dtype=np.int64)
        chromosome_count = 2 * len(population_samples)
        minor_count = np.minimum(alt_count, chromosome_count - alt_count)
        eligible = fully_called & (minor_count >= args.min_mac)

        positions_by_contig: list[np.ndarray] = []
        dosage_by_contig: list[np.ndarray] = []
        for contig in contigs:
            keep = eligible & (chrom == contig)
            contig_positions = positions[keep]
            if len(contig_positions) and np.any(np.diff(contig_positions) < 0):
                raise ValueError(f"VCF positions are not sorted within {contig}")
            positions_by_contig.append(contig_positions)
            dosage_by_contig.append(dosage[keep])

        population_metadata[population] = {
            "n_individuals": len(population_samples),
            "samples": population_samples,
            "n_input_variants": int(len(positions)),
            "n_complete_polymorphic_variants": int(np.count_nonzero(eligible)),
        }

        for distance_start in range(1, args.max_distance_bp + 1, args.bin_size_bp):
            distance_end = min(
                distance_start + args.bin_size_bp - 1, args.max_distance_bp
            )
            possible, selected = pair_indices_for_bin(
                positions_by_contig,
                distance_start,
                distance_end,
                args.pairs_per_bin,
                rng,
            )
            evaluated, mean, sd = summarize_r2(dosage_by_contig, selected)
            if evaluated > 1 and possible > 1 and math.isfinite(sd):
                finite_population_correction = math.sqrt(
                    max(possible - evaluated, 0) / (possible - 1)
                )
                monte_carlo_se = (
                    sd / math.sqrt(evaluated) * finite_population_correction
                )
            else:
                monte_carlo_se = 0.0 if evaluated == possible and evaluated > 0 else math.nan
            rows.append(
                {
                    "population": population,
                    "n_individuals": len(population_samples),
                    "distance_start_bp": distance_start,
                    "distance_end_bp": distance_end,
                    "distance_mid_bp": (distance_start + distance_end) / 2,
                    "n_possible_pairs": possible,
                    "n_sampled_pairs": evaluated,
                    "mean_r2": mean,
                    "sd_r2": sd,
                    "monte_carlo_se_r2": monte_carlo_se,
                }
            )

    output = Path(args.output)
    output.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = list(rows[0])
    with output.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=fieldnames, delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        for row in rows:
            writer.writerow(
                {
                    key: "NA" if isinstance(value, float) and not math.isfinite(value) else value
                    for key, value in row.items()
                }
            )

    metadata = {
        "vcf": str(Path(args.vcf).resolve()),
        "sample_manifest": str(Path(args.sample_manifest).resolve()),
        "populations": population_metadata,
        "max_distance_bp": args.max_distance_bp,
        "bin_size_bp": args.bin_size_bp,
        "pairs_per_bin": args.pairs_per_bin,
        "min_mac_inclusive": args.min_mac,
        "require_complete_genotypes_per_population": True,
        "seed": args.seed,
        "ld_statistic": "squared Pearson correlation of unphased diploid alternate-allele dosage",
        "pair_sampling": (
            "all eligible pairs when n_possible <= pairs_per_bin; otherwise a uniform "
            "sample without replacement from all eligible within-contig pairs in the bin"
        ),
        "no_intercontig_pairs": True,
    }
    metadata_output = Path(args.metadata_output)
    metadata_output.parent.mkdir(parents=True, exist_ok=True)
    with metadata_output.open("w") as handle:
        json.dump(metadata, handle, indent=2, sort_keys=True)
        handle.write("\n")

    print(
        f"Wrote {len(rows)} population-by-distance bins for "
        f"{sum(len(samples_by_population[p]) for p in populations)} individuals"
    )


if __name__ == "__main__":
    main()
