#!/usr/bin/env python3
"""Verify DGN archives and extract only manifest-selected chromosome 3R files."""

from __future__ import annotations

import argparse
import hashlib
import os
import re
from collections import defaultdict
from pathlib import Path, PurePosixPath
import tarfile
from typing import Dict, Iterable, List, Mapping, Sequence, Set

from dgn_pipeline_common import (
    archive_key_for_row,
    load_config,
    path_from,
    read_manifest_tsv,
    sample_sequence_path,
    validate_coordinate_config,
    write_tsv,
)


def digest(path: Path, algorithm: str) -> str:
    value = hashlib.new(algorithm)
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(8 * 1024 * 1024), b""):
            value.update(block)
    return value.hexdigest()


def aliases(row: Mapping[str, str]) -> Set[str]:
    """Return explicit stock/library aliases; never use SRA/SRX identifiers."""
    stock = row["Stock ID"].strip()
    library = row["Library ID"].strip()
    values = {stock, library}
    if library.endswith("-HE"):
        values.add(library[:-3])
    return {value for value in values if value}


def expected_basenames(row: Mapping[str, str]) -> Set[str]:
    names: Set[str] = set()
    for alias in aliases(row):
        names.add(f"{alias}_Chr3R.seq")
        names.add(f"{alias}_3R.seq")
    return names


def member_matches_sample(row: Mapping[str, str], member_name: str) -> bool:
    """Match a DGN member by explicit stock/library identity and chromosome.

    DGN archive releases have used both chromosome directories (for example,
    ``.../Chr3R/<sample>.seq``) and chromosome-suffixed basenames. Requiring a
    token-bounded stock or library alias avoids confusing, e.g., GA13 with
    GA130 while supporting either layout. SRA/SRX accessions are never aliases.
    """
    if not re.search(r"(?i)(?:chr)?3r", member_name):
        return False
    return any(
        re.search(rf"(?<![A-Za-z0-9]){re.escape(alias)}(?![A-Za-z0-9])", member_name)
        is not None
        for alias in aliases(row)
    )


def normalize_sequence(raw: bytes, member_name: str) -> bytes:
    sequence = b"".join(raw.split()).upper()
    invalid = set(sequence) - set(b"ACGTN")
    if invalid:
        display = ", ".join(repr(chr(value)) for value in sorted(invalid))
        raise ValueError(f"{member_name} contains symbols outside A/C/G/T/N: {display}")
    return sequence


def atomic_write_sequence(path: Path, sequence: bytes) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix(path.suffix + f".tmp.{os.getpid()}")
    with temporary.open("wb") as handle:
        handle.write(sequence)
        handle.write(b"\n")
    temporary.replace(path)


def extract_archive(
    archive_name: str,
    archive_path: Path,
    rows: Sequence[Mapping[str, str]],
    raw_dir: Path,
    expected_length: int,
) -> tuple[List[dict], List[dict]]:
    hits: Dict[str, List[str]] = defaultdict(list)
    maps: List[dict] = []
    inventory: List[dict] = []

    def process_sequence_member(
        sequence_archive: tarfile.TarFile,
        member: tarfile.TarInfo,
        logical_name: str,
    ) -> None:
        if not member.isfile():
            return
        basename = PurePosixPath(logical_name.rsplit("!", 1)[-1]).name
        if basename.startswith("._"):
            return
        if re.search(r"(?i)(?:chr)?3r", logical_name):
            inventory.append(
                {
                    "archive": archive_name,
                    "member": logical_name,
                    "basename": basename,
                    "stored_size": member.size,
                }
            )
        matching_rows = [
            row for row in rows if member_matches_sample(row, logical_name)
        ]
        if not matching_rows:
            return
        if len(matching_rows) != 1:
            stocks = [row["Stock ID"] for row in matching_rows]
            raise ValueError(
                f"Archive member {logical_name!r} maps to multiple samples: {stocks}"
            )

        row = matching_rows[0]
        stock = row["Stock ID"]
        hits[stock].append(logical_name)
        if len(hits[stock]) > 1:
            return
        source = sequence_archive.extractfile(member)
        if source is None:
            raise OSError(f"Could not read archive member {logical_name}")
        sequence = normalize_sequence(source.read(), logical_name)
        if len(sequence) != expected_length:
            raise ValueError(
                f"{logical_name} has {len(sequence):,} bases; expected dm3 3R length "
                f"{expected_length:,}"
            )
        output = sample_sequence_path(raw_dir, stock)
        atomic_write_sequence(output, sequence)
        maps.append(
            {
                "Order": row["Order"],
                "Stock ID": stock,
                "Library ID": row["Library ID"],
                "Country code": row["Country code"],
                "archive": archive_name,
                "archive_member": logical_name,
                "extracted_path": str(output),
                "sequence_length": len(sequence),
                "callable_bases": len(sequence) - sequence.count(b"N"),
                "missing_bases": sequence.count(b"N"),
                "sha256": hashlib.sha256(sequence).hexdigest(),
            }
        )

    # The official DPGP3 object has gzip magic despite its historical .tar.bz2
    # filename, whereas DPGP2 is genuinely bzip2. Detect compression by magic.
    # Each outer archive contains one uncompressed tar member per chromosome
    # arm, so descend only into the 3R tar instead of bulk-extracting an arm.
    with tarfile.open(archive_path, mode="r:*") as archive:
        for member in archive:
            if not member.isfile():
                continue
            if PurePosixPath(member.name).name.startswith("._"):
                # Ignore macOS AppleDouble metadata (including a tiny
                # ``._dpgp3_Chr3R.tar`` that is not a tar archive).
                continue
            is_3r_container = (
                member.name.lower().endswith(".tar")
                and re.search(r"(?i)(?:chr)?3r", member.name) is not None
            )
            if is_3r_container:
                source = archive.extractfile(member)
                if source is None:
                    raise OSError(f"Could not read nested archive {member.name}")
                with tarfile.open(fileobj=source, mode="r|*") as nested:
                    for inner_member in nested:
                        process_sequence_member(
                            nested,
                            inner_member,
                            f"{member.name}!{inner_member.name}",
                        )
            elif not member.name.lower().endswith(".tar"):
                # Also support releases that store sequences directly.
                process_sequence_member(archive, member, member.name)
            if len(hits) == len(rows) and all(len(value) == 1 for value in hits.values()):
                # All requested samples have been found unambiguously; avoid
                # decompressing chromosome containers that follow 3R.
                break

    problems = []
    for row in rows:
        stock = row["Stock ID"]
        count = len(hits[stock])
        if count != 1:
            candidates = sorted(expected_basenames(row))
            problems.append(f"{stock}: {count} matches; tried {candidates}; hits={hits[stock]}")
    if problems:
        raise ValueError(
            f"Archive {archive_path} did not map every manifest row exactly once:\n  "
            + "\n  ".join(problems)
        )
    return maps, inventory


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", default="config/analysis.yaml")
    parser.add_argument(
        "--manifest",
        help="Canonical TSV from 01_validate_manifest.py (default: <results>/manifest.canonical.tsv)",
    )
    parser.add_argument(
        "--skip-checksum",
        action="store_true",
        help="Skip archive MD5 checks (not recommended; intended only for repeated local debugging)",
    )
    args = parser.parse_args()

    config = load_config(args.config)
    validate_coordinate_config(config)
    result_dir = path_from(config, "results")
    manifest_path = (
        Path(args.manifest).resolve()
        if args.manifest
        else result_dir / "manifest.canonical.tsv"
    )
    rows = read_manifest_tsv(manifest_path)
    downloads = path_from(config, "downloads")
    raw_dir = path_from(config, "raw_3r")
    expected_length = int(config["coordinates"]["expected_arm_length"])

    all_maps: List[dict] = []
    all_inventory: List[dict] = []
    checksum_rows: List[dict] = []
    for archive_name in ("dpgp2", "dpgp3"):
        details = config["archives"][archive_name]
        archive_path = downloads / details["filename"]
        if not archive_path.is_file():
            raise FileNotFoundError(f"Missing archive: {archive_path}")
        observed_md5 = "SKIPPED" if args.skip_checksum else digest(archive_path, "md5")
        status = "skipped" if args.skip_checksum else "pass" if observed_md5 == details["md5"] else "fail"
        checksum_rows.append(
            {
                "archive": archive_name,
                "path": str(archive_path),
                "bytes": archive_path.stat().st_size,
                "expected_md5": details["md5"],
                "observed_md5": observed_md5,
                "status": status,
            }
        )
        if status == "fail":
            raise ValueError(
                f"MD5 mismatch for {archive_path}: expected {details['md5']}, observed {observed_md5}"
            )
        selected = [row for row in rows if archive_key_for_row(config, row) == archive_name]
        maps, inventory = extract_archive(
            archive_name, archive_path, selected, raw_dir, expected_length
        )
        all_maps.extend(maps)
        all_inventory.extend(inventory)

    all_maps.sort(key=lambda row: int(row["Order"]))
    if len(all_maps) != 61:
        raise AssertionError(f"Expected 61 extracted files, got {len(all_maps)}")
    write_tsv(
        result_dir / "archive_checksums.tsv",
        ("archive", "path", "bytes", "expected_md5", "observed_md5", "status"),
        checksum_rows,
    )
    write_tsv(
        result_dir / "archive_3R_inventory.tsv",
        ("archive", "member", "basename", "stored_size"),
        all_inventory,
    )
    write_tsv(
        result_dir / "sample_file_map.tsv",
        (
            "Order",
            "Stock ID",
            "Library ID",
            "Country code",
            "archive",
            "archive_member",
            "extracted_path",
            "sequence_length",
            "callable_bases",
            "missing_bases",
            "sha256",
        ),
        all_maps,
    )
    print(f"Extracted and validated {len(all_maps)} chromosome-3R sequences into {raw_dir}")
    print(f"Member mapping: {result_dir / 'sample_file_map.tsv'}")


if __name__ == "__main__":
    main()
