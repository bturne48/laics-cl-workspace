#!/usr/bin/env python3
"""Calculate whole-chromosome-arm DGN nucleotide-diversity references.

Full-arm sequences are streamed in chunks. DGN IBD and admixture masks are
applied in memory, so this script does not write duplicate full-arm sequences.
"""

from __future__ import annotations

import argparse
import hashlib
from collections import defaultdict
from contextlib import ExitStack
from pathlib import Path
from typing import BinaryIO, DefaultDict, Iterable, Mapping, Sequence
from zipfile import ZipFile

import numpy as np

from dgn_pi import VALID_CODES, aggregate_pairwise_complete
from dgn_pipeline_common import (
    load_config,
    parse_mask_table,
    path_from,
    read_manifest_tsv,
    sample_sequence_path,
    write_tsv,
)


Interval = tuple[int, int]
ACCUMULATED_FIELDS = (
    "difference_pair_sites",
    "callable_pair_sites",
    "maximum_pair_sites",
    "sites_with_at_least_two_callable",
    "segregating_sites",
)


def merge_intervals(intervals: Iterable[Interval]) -> list[Interval]:
    """Return the union of sorted or unsorted 0-based half-open intervals."""

    merged: list[list[int]] = []
    for left, right in sorted(intervals):
        if left < 0 or right < left:
            raise ValueError(f"Invalid half-open interval [{left}, {right})")
        if left == right:
            continue
        if not merged or left > merged[-1][1]:
            merged.append([left, right])
        else:
            merged[-1][1] = max(merged[-1][1], right)
    return [(left, right) for left, right in merged]


def mask_chunk(block: bytes, chunk_left: int, intervals: Sequence[Interval]) -> bytearray:
    """Replace mask overlaps in one sequence chunk with N."""

    masked = bytearray(block)
    chunk_right = chunk_left + len(masked)
    for mask_left, mask_right in intervals:
        if mask_right <= chunk_left:
            continue
        if mask_left >= chunk_right:
            break
        overlap_left = max(mask_left, chunk_left) - chunk_left
        overlap_right = min(mask_right, chunk_right) - chunk_left
        masked[overlap_left:overlap_right] = b"N" * (overlap_right - overlap_left)
    return masked


def read_chunk(handle: BinaryIO, path: Path, left: int, length: int) -> bytes:
    handle.seek(left)
    block = handle.read(length)
    if len(block) != length:
        raise ValueError(f"{path} yielded {len(block)} bases for [{left}, {left+length})")
    invalid = set(block) - VALID_CODES
    if invalid:
        raise ValueError(f"{path} contains invalid bytes in [{left}, {left+length}): {invalid}")
    return block


def load_mask_intervals(
    config: Mapping, selected_stocks: set[str]
) -> tuple[dict[str, list[Interval]], str]:
    """Load, validate, convert, expand, clip, and merge full-arm DGN masks."""

    downloads = path_from(config, "downloads")
    mask_details = config["archives"]["masking"]
    zip_path = downloads / mask_details["filename"]
    observed_sha256 = hashlib.sha256(zip_path.read_bytes()).hexdigest()
    expected_sha256 = mask_details.get("sha256")
    if not expected_sha256 or observed_sha256 != expected_sha256:
        raise ValueError(
            f"Masking package SHA-256 mismatch: expected {expected_sha256}, "
            f"observed {observed_sha256}"
        )

    with ZipFile(zip_path) as archive:
        ibd_records = parse_mask_table(archive.read("ibd_filter_tracts.txt"), "ibd_filter_tracts.txt")
        admixture_records = parse_mask_table(
            archive.read("admixture_filter_tracts.txt"), "admixture_filter_tracts.txt"
        )

    arm_length = int(config["coordinates"]["expected_arm_length"])
    chromosome = "Chr" + str(config["coordinates"]["chromosome_arm"])
    masking = config["masking"]
    intervals: DefaultDict[str, list[Interval]] = defaultdict(list)

    def add_records(records: Sequence[tuple[str, str, int, int]], flank: int) -> None:
        for sample, chrom, start_1, end_1 in records:
            if sample not in selected_stocks or chrom != chromosome:
                continue
            # Official tables are 1-based inclusive. Some IBD rows use zero as
            # a left-edge sentinel; max(0, ...) implements the documented clip.
            left = max(0, start_1 - 1 - flank)
            right = min(arm_length, end_1 + flank)
            if left < right:
                intervals[sample].append((left, right))

    if masking.get("apply_ibd", True):
        add_records(ibd_records, int(masking.get("ibd_flank_bp", 0)))
    if masking.get("apply_admixture", True):
        add_records(admixture_records, int(masking.get("admixture_flank_bp", 0)))

    return (
        {stock: merge_intervals(intervals.get(stock, [])) for stock in selected_stocks},
        observed_sha256,
    )


def zambia_groups(manifest: Sequence[Mapping[str, str]]) -> dict[str, list[str]]:
    groups: dict[str, list[str]] = {}
    for arrangement in ("ST", "INV"):
        stocks = [
            row["Stock ID"]
            for row in manifest
            if row["Deme"] == "Zambia" and row["Arrangement"] == arrangement
        ]
        if len(stocks) != 20:
            raise ValueError(f"Zambia {arrangement}: expected 20 samples, found {len(stocks)}")
        groups[arrangement] = stocks
    groups["ALL"] = groups["ST"] + groups["INV"]
    return groups


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", default="config/analysis.yaml")
    parser.add_argument("--manifest", help="Canonical manifest TSV")
    parser.add_argument("--output", help="Output TSV (default: <results>/whole_3R_pi.tsv)")
    parser.add_argument("--chunk-size", type=int, default=500_000)
    args = parser.parse_args()
    if args.chunk_size <= 0:
        parser.error("--chunk-size must be positive")

    config = load_config(args.config)
    results = path_from(config, "results")
    manifest_path = (
        Path(args.manifest).expanduser().resolve()
        if args.manifest
        else results / "manifest.canonical.tsv"
    )
    output_path = (
        Path(args.output).expanduser().resolve()
        if args.output
        else results / "whole_3R_pi.tsv"
    )
    manifest = read_manifest_tsv(manifest_path)
    groups = zambia_groups(manifest)
    stocks = [stock for arrangement in ("ST", "INV") for stock in groups[arrangement]]
    selected_stocks = set(stocks)

    arm_length = int(config["coordinates"]["expected_arm_length"])
    raw_dir = path_from(config, "raw_3r")
    paths = {stock: sample_sequence_path(raw_dir, stock) for stock in stocks}
    expected_bytes = arm_length + 1
    for path in paths.values():
        if not path.is_file():
            raise FileNotFoundError(path)
        if path.stat().st_size != expected_bytes:
            raise ValueError(f"{path} has {path.stat().st_size} bytes; expected {expected_bytes}")

    mask_intervals, mask_sha256 = load_mask_intervals(config, selected_stocks)
    totals: DefaultDict[tuple[str, str], DefaultDict[str, int]] = defaultdict(
        lambda: defaultdict(int)
    )

    with ExitStack() as stack:
        handles = {stock: stack.enter_context(paths[stock].open("rb")) for stock in stocks}
        chunk_number = 0
        for left in range(0, arm_length, args.chunk_size):
            length = min(args.chunk_size, arm_length - left)
            blocks = {
                stock: read_chunk(handles[stock], paths[stock], left, length) for stock in stocks
            }
            masked_blocks = {
                stock: mask_chunk(blocks[stock], left, mask_intervals[stock]) for stock in stocks
            }
            for variant, variant_blocks in (
                ("unmasked", blocks),
                ("ibd_admixture_masked", masked_blocks),
            ):
                for arrangement, group_stocks in groups.items():
                    matrix = np.stack(
                        [np.frombuffer(variant_blocks[stock], dtype=np.uint8) for stock in group_stocks],
                        axis=0,
                    )
                    stats = aggregate_pairwise_complete(matrix)
                    for field in ACCUMULATED_FIELDS:
                        totals[(variant, arrangement)][field] += int(stats[field])
            chunk_number += 1
            if chunk_number % 10 == 0 or left + length == arm_length:
                print(f"Processed {left + length:,}/{arm_length:,} bases", flush=True)

    threshold = float(config["statistics"]["minimum_group_callable_pair_fraction"])
    rows = []
    for variant in ("unmasked", "ibd_admixture_masked"):
        for arrangement in ("ST", "INV", "ALL"):
            stats = totals[(variant, arrangement)]
            numerator = stats["difference_pair_sites"]
            denominator = stats["callable_pair_sites"]
            maximum = stats["maximum_pair_sites"]
            callable_fraction = denominator / maximum
            pi = numerator / denominator if denominator else None
            passes = denominator > 0 and callable_fraction >= threshold
            rows.append(
                {
                    "variant": variant,
                    "cohort": "primary",
                    "population_id": "pop0",
                    "deme": "Zambia",
                    "arrangement": arrangement,
                    "n_samples": len(groups[arrangement]),
                    "chromosome": config["coordinates"]["chromosome_arm"],
                    "genomic_start_1based_inclusive": 1,
                    "genomic_end_1based_inclusive": arm_length,
                    "arm_length": arm_length,
                    **{field: stats[field] for field in ACCUMULATED_FIELDS},
                    "callable_pair_fraction": f"{callable_fraction:.12g}",
                    "pi_estimator": "aggregate_pairwise_complete",
                    "pi_unfiltered": "" if pi is None else f"{pi:.12g}",
                    "minimum_callable_pair_fraction": f"{threshold:.9f}",
                    "passes_callable_filter": int(passes),
                    "pi": "" if pi is None or not passes else f"{pi:.12g}",
                    "mask_package_sha256": mask_sha256,
                }
            )

    fields = (
        "variant", "cohort", "population_id", "deme", "arrangement", "n_samples",
        "chromosome", "genomic_start_1based_inclusive", "genomic_end_1based_inclusive",
        "arm_length", "difference_pair_sites", "callable_pair_sites", "maximum_pair_sites",
        "callable_pair_fraction", "sites_with_at_least_two_callable", "segregating_sites",
        "pi_estimator", "pi_unfiltered", "minimum_callable_pair_fraction",
        "passes_callable_filter", "pi", "mask_package_sha256",
    )
    write_tsv(output_path, fields, rows)
    print(f"Wrote {len(rows)} whole-arm rows to {output_path}")


if __name__ == "__main__":
    main()
