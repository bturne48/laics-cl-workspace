#!/usr/bin/env python3
"""Calculate Zambia dXY, Hudson Fst, Tajima's D, and local LD in 100-kb windows."""

from __future__ import annotations

import argparse
from contextlib import ExitStack
from pathlib import Path
from typing import BinaryIO, Mapping, Sequence

import numpy as np

from dgn_pi import VALID_CODES, aggregate_pairwise_complete
from dgn_pipeline_common import (
    load_config,
    path_from,
    read_manifest_tsv,
    sample_sequence_path,
    validate_coordinate_config,
    windows,
    write_tsv,
)
from dgn_secondary_stats import (
    cross_pairwise_complete,
    hudson_fst,
    tajimas_d_complete_case,
    window_ld_r2,
)


def zambia_groups(manifest: Sequence[Mapping[str, str]]) -> dict[str, list[str]]:
    groups = {}
    for arrangement in ("ST", "INV"):
        stocks = [
            row["Stock ID"]
            for row in manifest
            if row["Deme"] == "Zambia" and row["Arrangement"] == arrangement
        ]
        if len(stocks) != 20:
            raise ValueError(f"Zambia {arrangement}: expected 20 samples, found {len(stocks)}")
        groups[arrangement] = stocks
    return groups


def read_window(handle: BinaryIO, path: Path, left: int, length: int) -> bytes:
    handle.seek(left)
    block = handle.read(length)
    if len(block) != length:
        raise ValueError(f"{path} yielded {len(block)} bases for [{left}, {left+length})")
    invalid = set(block) - VALID_CODES
    if invalid:
        raise ValueError(f"{path} contains invalid bytes: {sorted(invalid)}")
    return block


def format_number(value: float | None) -> str:
    return "" if value is None else f"{value:.12g}"


def coordinate_fields(config: Mapping, window_index: int, left: int, right: int) -> dict:
    coords = config["coordinates"]
    return {
        "window_index": window_index,
        "chromosome": coords["chromosome_arm"],
        "relative_start_0based_halfopen": left,
        "relative_end_0based_halfopen": right,
        "genomic_start_1based_inclusive": int(coords["source_start"]) + left,
        "genomic_end_1based_inclusive": int(coords["source_start"]) + right - 1,
        "window_length": right - left,
        "is_short_final_window": int(
            right == int(coords["interval_length"])
            and right - left < int(coords["window_size"])
        ),
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", default="config/analysis_1mb_flanks.yaml")
    parser.add_argument("--manifest", help="Canonical manifest TSV")
    parser.add_argument("--differentiation-output", help="dXY/Fst output TSV")
    parser.add_argument("--within-output", help="Tajima/LD output TSV")
    parser.add_argument("--ld-min-distance", type=int, default=1_000)
    parser.add_argument("--ld-max-distance", type=int, default=10_000)
    parser.add_argument("--ld-min-maf", type=float, default=0.1)
    args = parser.parse_args()

    config = load_config(args.config)
    validate_coordinate_config(config)
    results = path_from(config, "results")
    manifest_path = (
        Path(args.manifest).expanduser().resolve()
        if args.manifest
        else path_from(config, "work_root") / "results" / "manifest.canonical.tsv"
    )
    differentiation_output = (
        Path(args.differentiation_output).expanduser().resolve()
        if args.differentiation_output
        else results / "empirical_dxy_fst_100kb.tsv"
    )
    within_output = (
        Path(args.within_output).expanduser().resolve()
        if args.within_output
        else results / "empirical_tajima_ld_100kb.tsv"
    )

    manifest = read_manifest_tsv(manifest_path)
    groups = zambia_groups(manifest)
    stocks = groups["ST"] + groups["INV"]
    sequence_dir = path_from(config, "analysis_unmasked")
    interval_length = int(config["coordinates"]["interval_length"])
    paths = {stock: sample_sequence_path(sequence_dir, stock) for stock in stocks}
    for path in paths.values():
        if not path.is_file():
            raise FileNotFoundError(path)
        if path.stat().st_size != interval_length + 1:
            raise ValueError(f"{path} has {path.stat().st_size} bytes; expected {interval_length+1}")

    threshold = float(config["statistics"]["minimum_group_callable_pair_fraction"])
    differentiation_rows = []
    within_rows = []
    with ExitStack() as stack:
        handles = {stock: stack.enter_context(paths[stock].open("rb")) for stock in stocks}
        for window_index, left, right in windows(config):
            length = right - left
            blocks = {
                stock: read_window(handles[stock], paths[stock], left, length) for stock in stocks
            }
            matrices = {
                arrangement: np.stack(
                    [np.frombuffer(blocks[stock], dtype=np.uint8) for stock in group_stocks],
                    axis=0,
                )
                for arrangement, group_stocks in groups.items()
            }
            within_pi = {
                arrangement: aggregate_pairwise_complete(matrix)
                for arrangement, matrix in matrices.items()
            }
            cross = cross_pairwise_complete(matrices["ST"], matrices["INV"])
            fst = hudson_fst(
                within_pi["ST"]["pi_unfiltered"],
                within_pi["INV"]["pi_unfiltered"],
                cross["dxy"],
            )
            passes_differentiation = (
                within_pi["ST"]["callable_pair_fraction"] >= threshold
                and within_pi["INV"]["callable_pair_fraction"] >= threshold
                and cross["cross_callable_pair_fraction"] >= threshold
            )
            coords = coordinate_fields(config, window_index, left, right)
            differentiation_rows.append(
                {
                    "variant": "unmasked",
                    "cohort": "primary",
                    "population_id": "pop0",
                    "deme": "Zambia",
                    "comparison": "ST_vs_INV",
                    "n_st": len(groups["ST"]),
                    "n_inv": len(groups["INV"]),
                    **coords,
                    "cross_difference_pair_sites": cross["cross_difference_pair_sites"],
                    "cross_callable_pair_sites": cross["cross_callable_pair_sites"],
                    "maximum_cross_pair_sites": cross["maximum_cross_pair_sites"],
                    "cross_callable_pair_fraction": format_number(
                        cross["cross_callable_pair_fraction"]
                    ),
                    "sites_with_cross_comparisons": cross["sites_with_cross_comparisons"],
                    "pi_st": format_number(within_pi["ST"]["pi_unfiltered"]),
                    "pi_inv": format_number(within_pi["INV"]["pi_unfiltered"]),
                    "pi_within_mean": format_number(fst["pi_within_mean"]),
                    "dxy": format_number(cross["dxy"]),
                    "hudson_fst_numerator": format_number(fst["hudson_fst_numerator"]),
                    "hudson_fst": format_number(fst["hudson_fst"]),
                    "minimum_callable_pair_fraction": f"{threshold:.9f}",
                    "passes_callable_filter": int(passes_differentiation),
                }
            )

            for arrangement in ("ST", "INV"):
                tajima = tajimas_d_complete_case(matrices[arrangement])
                ld = window_ld_r2(
                    matrices[arrangement],
                    min_distance=args.ld_min_distance,
                    max_distance=args.ld_max_distance,
                    min_maf=args.ld_min_maf,
                )
                if tajima["complete_callable_sites"] != ld["complete_callable_sites"]:
                    raise AssertionError("Tajima and LD complete-case site counts disagree")
                passes_complete = tajima["complete_callable_fraction"] >= threshold
                within_rows.append(
                    {
                        "variant": "unmasked",
                        "cohort": "primary",
                        "population_id": "pop0",
                        "deme": "Zambia",
                        "arrangement": arrangement,
                        "n_samples": len(groups[arrangement]),
                        **coords,
                        "complete_callable_sites": tajima["complete_callable_sites"],
                        "complete_callable_fraction": format_number(
                            tajima["complete_callable_fraction"]
                        ),
                        "segregating_sites": tajima["segregating_sites"],
                        "multiallelic_sites": tajima["multiallelic_sites"],
                        "mean_pairwise_differences": format_number(
                            tajima["mean_pairwise_differences"]
                        ),
                        "pi_complete_per_site": format_number(tajima["pi_complete_per_site"]),
                        "theta_watterson_total": format_number(
                            tajima["theta_watterson_total"]
                        ),
                        "theta_watterson_per_site": format_number(
                            tajima["theta_watterson_per_site"]
                        ),
                        "tajimas_d": format_number(tajima["tajimas_d"]),
                        "biallelic_snps": ld["biallelic_snps"],
                        "maf_filtered_snps": ld["maf_filtered_snps"],
                        "ld_pair_count": ld["ld_pair_count"],
                        "mean_r2": format_number(ld["mean_r2"]),
                        "ld_min_distance_bp": ld["ld_min_distance_bp"],
                        "ld_max_distance_bp": ld["ld_max_distance_bp"],
                        "ld_min_maf": format_number(ld["ld_min_maf"]),
                        "minimum_complete_callable_fraction": f"{threshold:.9f}",
                        "passes_complete_callable_filter": int(passes_complete),
                    }
                )
            if (window_index + 1) % 10 == 0:
                print(f"Processed {window_index + 1} windows", flush=True)

    write_tsv(differentiation_output, tuple(differentiation_rows[0]), differentiation_rows)
    write_tsv(within_output, tuple(within_rows[0]), within_rows)
    print(f"Wrote {len(differentiation_rows)} rows to {differentiation_output}")
    print(f"Wrote {len(within_rows)} rows to {within_output}")


if __name__ == "__main__":
    main()
