#!/usr/bin/env python3
"""Calculate masked and unmasked 100-kb nucleotide diversity for DGN groups.

The primary estimator is aggregate pairwise-complete pi: the sum of pairwise
nucleotide differences over sites divided by the sum of callable pair-site
comparisons. Missing bases (N) contribute to neither numerator nor denominator.
"""

from __future__ import annotations

import argparse
from contextlib import ExitStack
from pathlib import Path
from typing import BinaryIO, List, Mapping, Sequence

import numpy as np

from dgn_pipeline_common import (
    load_config,
    path_from,
    read_manifest_tsv,
    sample_sequence_path,
    validate_coordinate_config,
    windows,
    write_tsv,
)
from dgn_pi import VALID_CODES, aggregate_pairwise_complete


def analysis_groups(manifest: Sequence[Mapping[str, str]]) -> List[dict]:
    """Build four primary groups and two WA haploid-only sensitivity groups."""

    groups: List[dict] = []
    definitions = (
        ("primary", "pop0", "Zambia", "ST", None, 20),
        ("primary", "pop0", "Zambia", "INV", None, 20),
        ("primary", "pop1", "West Africa", "ST", None, 11),
        ("primary", "pop1", "West Africa", "INV", None, 10),
        ("west_africa_haploid_only", "pop1", "West Africa", "ST", "haploid_embryo", 10),
        ("west_africa_haploid_only", "pop1", "West Africa", "INV", "haploid_embryo", 8),
    )
    for cohort, population_id, deme, arrangement, genome_type, expected in definitions:
        rows = [
            row
            for row in manifest
            if row["Deme"] == deme
            and row["Arrangement"] == arrangement
            and (genome_type is None or row["Genome type"] == genome_type)
        ]
        if len(rows) != expected:
            raise ValueError(
                f"{cohort}/{deme}/{arrangement}: expected {expected} samples, found {len(rows)}"
            )
        groups.append(
            {
                "cohort": cohort,
                "population_id": population_id,
                "deme": deme,
                "arrangement": arrangement,
                "stocks": [row["Stock ID"] for row in rows],
            }
        )
    return groups


def read_window(handle: BinaryIO, path: Path, left: int, length: int) -> bytes:
    handle.seek(left)
    block = handle.read(length)
    if len(block) != length:
        raise ValueError(
            f"{path} yielded {len(block)} bytes for [{left}, {left+length}); expected {length}. "
            "Payne files must be single-line sequences with no FASTA header."
        )
    invalid = set(block) - VALID_CODES
    if invalid:
        raise ValueError(f"{path} contains invalid bytes in window: {sorted(invalid)}")
    return block


def calculate_rows_for_variant(
    config: Mapping,
    manifest: Sequence[Mapping[str, str]],
    groups: Sequence[Mapping],
    variant: str,
    sequence_dir: Path,
) -> List[dict]:
    coords = config["coordinates"]
    threshold = float(config["statistics"]["minimum_group_callable_pair_fraction"])
    interval_length = int(coords["interval_length"])
    source_start = int(coords["source_start"])
    stocks = [row["Stock ID"] for row in manifest]
    paths = {stock: sample_sequence_path(sequence_dir, stock) for stock in stocks}
    missing = [str(path) for path in paths.values() if not path.is_file()]
    if missing:
        raise FileNotFoundError(
            f"Missing {len(missing)} {variant} Payne sequence files; first missing: {missing[0]}"
        )
    for path in paths.values():
        expected_bytes = interval_length + 1
        if path.stat().st_size != expected_bytes:
            raise ValueError(
                f"{path} has {path.stat().st_size} bytes; expected {expected_bytes} "
                "(8,311,802 bases plus newline)"
            )

    output: List[dict] = []
    with ExitStack() as stack:
        handles = {stock: stack.enter_context(paths[stock].open("rb")) for stock in stocks}
        for window_index, left, right in windows(config):
            length = right - left
            blocks = {
                stock: read_window(handles[stock], paths[stock], left, length)
                for stock in stocks
            }
            for group in groups:
                matrix = np.stack(
                    [np.frombuffer(blocks[stock], dtype=np.uint8) for stock in group["stocks"]],
                    axis=0,
                )
                stats = aggregate_pairwise_complete(matrix)
                passes = (
                    stats["callable_pair_sites"] > 0
                    and stats["callable_pair_fraction"] >= threshold
                )
                raw_pi = stats["pi_unfiltered"]
                output.append(
                    {
                        "variant": variant,
                        "cohort": group["cohort"],
                        "population_id": group["population_id"],
                        "deme": group["deme"],
                        "arrangement": group["arrangement"],
                        "n_samples": len(group["stocks"]),
                        "window_index": window_index,
                        "chromosome": coords["chromosome_arm"],
                        "relative_start_0based_halfopen": left,
                        "relative_end_0based_halfopen": right,
                        "genomic_start_1based_inclusive": source_start + left,
                        "genomic_end_1based_inclusive": source_start + right - 1,
                        "window_length": length,
                        "is_short_final_window": int(
                            right == interval_length and length < int(coords["window_size"])
                        ),
                        "difference_pair_sites": stats["difference_pair_sites"],
                        "callable_pair_sites": stats["callable_pair_sites"],
                        "maximum_pair_sites": stats["maximum_pair_sites"],
                        "callable_pair_fraction": f"{stats['callable_pair_fraction']:.9f}",
                        "sites_with_at_least_two_callable": stats[
                            "sites_with_at_least_two_callable"
                        ],
                        "segregating_sites": stats["segregating_sites"],
                        "pi_estimator": "aggregate_pairwise_complete",
                        "pi_unfiltered": "" if raw_pi is None else f"{raw_pi:.12g}",
                        "minimum_callable_pair_fraction": f"{threshold:.9f}",
                        "passes_callable_filter": int(passes),
                        "pi": "" if not passes or raw_pi is None else f"{raw_pi:.12g}",
                    }
                )
    return output


OUTPUT_FIELDS = (
    "variant", "cohort", "population_id", "deme", "arrangement", "n_samples",
    "window_index", "chromosome", "relative_start_0based_halfopen",
    "relative_end_0based_halfopen", "genomic_start_1based_inclusive",
    "genomic_end_1based_inclusive", "window_length", "is_short_final_window",
    "difference_pair_sites", "callable_pair_sites", "maximum_pair_sites",
    "callable_pair_fraction", "sites_with_at_least_two_callable", "segregating_sites",
    "pi_estimator", "pi_unfiltered", "minimum_callable_pair_fraction",
    "passes_callable_filter", "pi",
)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", default="config/analysis.yaml")
    parser.add_argument("--manifest", help="Canonical manifest TSV")
    parser.add_argument("--output", help="Output TSV (default: <results>/empirical_100kb.tsv)")
    args = parser.parse_args()

    config = load_config(args.config)
    validate_coordinate_config(config)
    results = path_from(config, "results")
    manifest_path = (
        Path(args.manifest).expanduser().resolve()
        if args.manifest
        else results / "manifest.canonical.tsv"
    )
    output_path = (
        Path(args.output).expanduser().resolve()
        if args.output
        else results / "empirical_100kb.tsv"
    )
    manifest = read_manifest_tsv(manifest_path)
    groups = analysis_groups(manifest)

    rows: List[dict] = []
    rows.extend(
        calculate_rows_for_variant(
            config, manifest, groups, "unmasked", path_from(config, "analysis_unmasked")
        )
    )
    rows.extend(
        calculate_rows_for_variant(
            config, manifest, groups, "ibd_admixture_masked", path_from(config, "analysis_masked")
        )
    )
    expected_windows = sum(1 for _ in windows(config))
    expected_rows = 2 * len(groups) * expected_windows
    if len(rows) != expected_rows:
        raise AssertionError(f"Expected {expected_rows} output rows, generated {len(rows)}")
    write_tsv(output_path, OUTPUT_FIELDS, rows)
    print(f"Wrote {len(rows)} group-window rows to {output_path}")


if __name__ == "__main__":
    main()
