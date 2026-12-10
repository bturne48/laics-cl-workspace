#!/usr/bin/env python3
"""Slice the Payne interval, apply DGN masks, and quantify callability."""

from __future__ import annotations

import argparse
import hashlib
import os
from collections import defaultdict
from pathlib import Path
from typing import DefaultDict, Dict, Iterable, List, Mapping, Sequence, Tuple
from zipfile import ZipFile

from dgn_pipeline_common import (
    load_config,
    parse_mask_table,
    path_from,
    read_manifest_tsv,
    sample_sequence_path,
    validate_coordinate_config,
    windows,
    write_tsv,
)


def read_sequence(path: Path, expected_length: int) -> bytes:
    with path.open("rb") as handle:
        sequence = b"".join(handle.read().split()).upper()
    if len(sequence) != expected_length:
        raise ValueError(f"{path} has {len(sequence):,} bases; expected {expected_length:,}")
    invalid = set(sequence) - set(b"ACGTN")
    if invalid:
        raise ValueError(f"{path} contains invalid sequence bytes: {sorted(invalid)}")
    return sequence


def atomic_write_sequence(path: Path, sequence: bytes | bytearray) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix(path.suffix + f".tmp.{os.getpid()}")
    with temporary.open("wb") as handle:
        handle.write(sequence)
        handle.write(b"\n")
    temporary.replace(path)


def callable_count(sequence: bytes | bytearray) -> int:
    return sum(sequence.count(base) for base in (65, 67, 71, 84))


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", default="config/analysis.yaml")
    parser.add_argument("--manifest", help="Canonical manifest TSV")
    args = parser.parse_args()

    config = load_config(args.config)
    validate_coordinate_config(config)
    results = path_from(config, "results")
    manifest_path = (
        Path(args.manifest).resolve()
        if args.manifest
        else results / "manifest.canonical.tsv"
    )
    manifest = read_manifest_tsv(manifest_path)
    raw_dir = path_from(config, "raw_3r")
    unmasked_dir = path_from(config, "analysis_unmasked")
    masked_dir = path_from(config, "analysis_masked")
    downloads = path_from(config, "downloads")

    coords = config["coordinates"]
    arm_length = int(coords["expected_arm_length"])
    interval_start = int(coords["internal_start"])
    interval_end = int(coords["internal_end"])
    interval_length = int(coords["interval_length"])
    chromosome = "Chr" + str(coords["chromosome_arm"])

    masking_config = config["masking"]
    zip_path = downloads / config["archives"]["masking"]["filename"]
    if not zip_path.is_file():
        raise FileNotFoundError(f"Missing masking package: {zip_path}")
    package_sha256 = hashlib.sha256(zip_path.read_bytes()).hexdigest()
    expected_package_sha256 = config["archives"]["masking"].get("sha256")
    if not expected_package_sha256:
        raise ValueError("archives.masking.sha256 must pin the masking package")
    if package_sha256 != expected_package_sha256:
        raise ValueError(
            f"SHA-256 mismatch for {zip_path}: expected {expected_package_sha256}, "
            f"observed {package_sha256}"
        )
    with ZipFile(zip_path) as archive:
        ibd_member = "ibd_filter_tracts.txt"
        admixture_member = "admixture_filter_tracts.txt"
        ibd_records = parse_mask_table(archive.read(ibd_member), ibd_member)
        admixture_records = parse_mask_table(archive.read(admixture_member), admixture_member)
        mask_provenance = [
            {
                "package": str(zip_path),
                "package_sha256": package_sha256,
                "member": member,
                "member_sha256": hashlib.sha256(archive.read(member)).hexdigest(),
                "records": len(records),
            }
            for member, records in (
                (ibd_member, ibd_records),
                (admixture_member, admixture_records),
            )
        ]

    masks_by_sample: DefaultDict[str, List[Tuple[str, int, int, int]]] = defaultdict(list)
    if masking_config.get("apply_ibd", True):
        flank = int(masking_config.get("ibd_flank_bp", 0))
        for sample, chrom, start, end in ibd_records:
            if chrom == chromosome:
                masks_by_sample[sample].append(("IBD", start, end, flank))
    if masking_config.get("apply_admixture", True):
        flank = int(masking_config.get("admixture_flank_bp", 0))
        for sample, chrom, start, end in admixture_records:
            if chrom == chromosome:
                masks_by_sample[sample].append(("admixture", start, end, flank))

    sequence_qc: List[dict] = []
    window_qc: List[dict] = []
    interval_audit: List[dict] = []

    for row in manifest:
        stock = row["Stock ID"]
        full_path = sample_sequence_path(raw_dir, stock)
        full_sequence = read_sequence(full_path, arm_length)
        unmasked = full_sequence[interval_start:interval_end]
        if len(unmasked) != interval_length:
            raise AssertionError(f"Slice length mismatch for {stock}")
        masked = bytearray(unmasked)

        for source, start_1, end_1, flank in sorted(masks_by_sample.get(stock, [])):
            # Mask-table coordinates are 1-based inclusive. Expand symmetrically,
            # then convert to absolute 0-based half-open coordinates.
            expanded_start_0 = max(0, start_1 - 1 - flank)
            expanded_end_0 = min(arm_length, end_1 + flank)
            clipped_start_0 = max(expanded_start_0, interval_start)
            clipped_end_0 = min(expanded_end_0, interval_end)
            overlaps = clipped_start_0 < clipped_end_0
            if overlaps:
                relative_start = clipped_start_0 - interval_start
                relative_end = clipped_end_0 - interval_start
                masked[relative_start:relative_end] = b"N" * (relative_end - relative_start)
            else:
                relative_start = relative_end = ""
            interval_audit.append(
                {
                    "Stock ID": stock,
                    "mask_source": source,
                    "chromosome": chromosome,
                    "original_start_1based_inclusive": start_1,
                    "original_end_1based_inclusive": end_1,
                    "flank_bp_each_side": flank,
                    "expanded_start_0based_halfopen": expanded_start_0,
                    "expanded_end_0based_halfopen": expanded_end_0,
                    "clipped_start_0based_halfopen": clipped_start_0 if overlaps else "",
                    "clipped_end_0based_halfopen": clipped_end_0 if overlaps else "",
                    "relative_start_0based_halfopen": relative_start,
                    "relative_end_0based_halfopen": relative_end,
                    "overlaps_payne": int(overlaps),
                }
            )

        unmasked_path = sample_sequence_path(unmasked_dir, stock)
        masked_path = sample_sequence_path(masked_dir, stock)
        atomic_write_sequence(unmasked_path, unmasked)
        atomic_write_sequence(masked_path, masked)
        unmasked_callable = callable_count(unmasked)
        masked_callable = callable_count(masked)
        newly_masked = masked.count(78) - unmasked.count(78)
        base_fields = {
            "Order": row["Order"],
            "Deme": row["Deme"],
            "Country code": row["Country code"],
            "Stock ID": stock,
            "Library ID": row["Library ID"],
            "Genome type": row["Genome type"],
            "Arrangement": row["Arrangement"],
        }
        for variant, sequence, output_path, call, added_mask in (
            ("unmasked", unmasked, unmasked_path, unmasked_callable, 0),
            ("ibd_admixture_masked", masked, masked_path, masked_callable, newly_masked),
        ):
            sequence_qc.append(
                {
                    **base_fields,
                    "variant": variant,
                    "sequence_path": str(output_path),
                    "length": interval_length,
                    "callable_bases": call,
                    "missing_bases": interval_length - call,
                    "callable_fraction": f"{call / interval_length:.9f}",
                    "newly_masked_bases": added_mask,
                }
            )
            for window_index, left, right in windows(config):
                chunk = sequence[left:right]
                window_callable = callable_count(chunk)
                genomic_start_1 = int(coords["source_start"]) + left
                genomic_end_1 = int(coords["source_start"]) + right - 1
                window_qc.append(
                    {
                        **base_fields,
                        "variant": variant,
                        "window_index": window_index,
                        "relative_start_0based_halfopen": left,
                        "relative_end_0based_halfopen": right,
                        "genomic_start_1based_inclusive": genomic_start_1,
                        "genomic_end_1based_inclusive": genomic_end_1,
                        "window_length": right - left,
                        "callable_bases": window_callable,
                        "missing_bases": right - left - window_callable,
                        "callable_fraction": f"{window_callable / (right-left):.9f}",
                    }
                )

    write_tsv(
        results / "masking_provenance.tsv",
        ("package", "package_sha256", "member", "member_sha256", "records"),
        mask_provenance,
    )
    write_tsv(
        results / "mask_intervals_applied.tsv",
        (
            "Stock ID",
            "mask_source",
            "chromosome",
            "original_start_1based_inclusive",
            "original_end_1based_inclusive",
            "flank_bp_each_side",
            "expanded_start_0based_halfopen",
            "expanded_end_0based_halfopen",
            "clipped_start_0based_halfopen",
            "clipped_end_0based_halfopen",
            "relative_start_0based_halfopen",
            "relative_end_0based_halfopen",
            "overlaps_payne",
        ),
        interval_audit,
    )
    qc_fields = (
        "Order",
        "Deme",
        "Country code",
        "Stock ID",
        "Library ID",
        "Genome type",
        "Arrangement",
    )
    write_tsv(
        results / "sequence_qc.tsv",
        qc_fields
        + (
            "variant",
            "sequence_path",
            "length",
            "callable_bases",
            "missing_bases",
            "callable_fraction",
            "newly_masked_bases",
        ),
        sequence_qc,
    )
    write_tsv(
        results / "sample_window_callability.tsv",
        qc_fields
        + (
            "variant",
            "window_index",
            "relative_start_0based_halfopen",
            "relative_end_0based_halfopen",
            "genomic_start_1based_inclusive",
            "genomic_end_1based_inclusive",
            "window_length",
            "callable_bases",
            "missing_bases",
            "callable_fraction",
        ),
        window_qc,
    )
    print(f"Wrote Payne slices for {len(manifest)} samples")
    print(f"Unmasked: {unmasked_dir}")
    print(f"IBD/admixture masked: {masked_dir}")
    print(f"QC: {results / 'sequence_qc.tsv'}")


if __name__ == "__main__":
    main()
