#!/usr/bin/env python3
"""Validate and canonicalize the fixed 61-genome In(3R)P manifest.

Only the Python standard library is used.  In particular, the small XLSX reader
below deliberately indexes cells by their Excel references (A, B, ..., L), so a
blank cell cannot shift every subsequent value into the wrong manifest column.
"""

from __future__ import annotations

import argparse
import csv
import os
import posixpath
import re
import sys
import tempfile
import xml.etree.ElementTree as ET
from collections import Counter
from pathlib import Path
from typing import Iterable, Mapping, Sequence
from zipfile import BadZipFile, ZipFile


HEADERS = (
    "Order",
    "Deme",
    "Country code",
    "Stock ID",
    "Library ID",
    "SRA Accession",
    "Genome type",
    "Arrangement",
    "In(3R)P raw",
    "In(3R)K raw",
    "Focal genome represented",
    "Original source row",
)

POPULATION_ID = {"Zambia": "pop0", "West Africa": "pop1"}
EXPECTED_GROUP_COUNTS = {
    ("Zambia", "ST"): 20,
    ("Zambia", "INV"): 20,
    ("West Africa", "ST"): 11,
    ("West Africa", "INV"): 10,
}
EXPECTED_COUNTRY_COUNTS = {
    ("ZI", "ST"): 20,
    ("ZI", "INV"): 20,
    ("CO", "INV"): 2,
    ("GA", "ST"): 5,
    ("GA", "INV"): 4,
    ("GU", "ST"): 2,
    ("GU", "INV"): 3,
    ("NG", "ST"): 4,
    ("NG", "INV"): 1,
}
COUNTRY_DEME = {
    "ZI": "Zambia",
    "CO": "West Africa",
    "GA": "West Africa",
    "GU": "West Africa",
    "NG": "West Africa",
}
EXPECTED_HOMOZYGOUS_LINES = {
    "CO16-3": "INV",
    "GU11-3": "INV",
    "GU3-3": "ST",
}

MAIN_NS = "http://schemas.openxmlformats.org/spreadsheetml/2006/main"
DOC_REL_NS = "http://schemas.openxmlformats.org/officeDocument/2006/relationships"
PKG_REL_NS = "http://schemas.openxmlformats.org/package/2006/relationships"
CELL_REFERENCE_RE = re.compile(r"^([A-Z]+)([1-9][0-9]*)$")
ACCESSION_RE = re.compile(r"^SR[RX][0-9]+$")


class ManifestError(ValueError):
    """The manifest cannot be interpreted or violates a required invariant."""


def _column_index(reference: str) -> int:
    match = CELL_REFERENCE_RE.fullmatch(reference)
    if match is None:
        raise ManifestError(f"invalid Excel cell reference: {reference!r}")
    value = 0
    for character in match.group(1):
        value = value * 26 + ord(character) - ord("A") + 1
    return value - 1


def _shared_strings(archive: ZipFile) -> list[str]:
    path = "xl/sharedStrings.xml"
    if path not in archive.namelist():
        return []
    try:
        root = ET.fromstring(archive.read(path))
    except ET.ParseError as exc:
        raise ManifestError(f"cannot parse {path}: {exc}") from exc
    namespace = {"x": MAIN_NS}
    return [
        "".join(node.text or "" for node in item.findall(".//x:t", namespace))
        for item in root.findall("x:si", namespace)
    ]


def _cell_value(cell: ET.Element, shared_strings: Sequence[str]) -> str:
    cell_type = cell.get("t", "n")
    namespace = {"x": MAIN_NS}
    if cell_type == "inlineStr":
        return "".join(
            node.text or "" for node in cell.findall(".//x:is/x:t", namespace)
        )
    value_node = cell.find("x:v", namespace)
    if value_node is None:
        return ""
    value = value_node.text or ""
    if cell_type == "s":
        try:
            return shared_strings[int(value)]
        except (ValueError, IndexError) as exc:
            raise ManifestError(f"invalid shared-string index: {value!r}") from exc
    if cell_type == "b":
        return "TRUE" if value == "1" else "FALSE"
    return value


def _manifest_sheet_path(archive: ZipFile) -> str:
    try:
        workbook = ET.fromstring(archive.read("xl/workbook.xml"))
        relationships = ET.fromstring(
            archive.read("xl/_rels/workbook.xml.rels")
        )
    except KeyError as exc:
        raise ManifestError(f"invalid XLSX: missing {exc.args[0]}") from exc
    except ET.ParseError as exc:
        raise ManifestError(f"invalid XLSX workbook XML: {exc}") from exc

    relationship_targets = {
        node.get("Id"): node.get("Target")
        for node in relationships.findall(f"{{{PKG_REL_NS}}}Relationship")
    }
    sheets = workbook.findall(f".//{{{MAIN_NS}}}sheet")
    matches = [sheet for sheet in sheets if sheet.get("name") == "Manifest"]
    if len(matches) != 1:
        names = [sheet.get("name", "") for sheet in sheets]
        raise ManifestError(
            "XLSX must contain exactly one sheet named 'Manifest'; "
            f"found sheet names {names!r}"
        )
    relationship_id = matches[0].get(f"{{{DOC_REL_NS}}}id")
    target = relationship_targets.get(relationship_id)
    if not target:
        raise ManifestError("Manifest worksheet relationship is missing")
    if target.startswith("/"):
        path = posixpath.normpath(target.lstrip("/"))
    else:
        path = posixpath.normpath(posixpath.join("xl", target))
    if path.startswith("../") or path not in archive.namelist():
        raise ManifestError(f"Manifest worksheet target is invalid: {target!r}")
    return path


def _read_xlsx_rows(path: Path) -> list[list[str]]:
    try:
        with ZipFile(path) as archive:
            shared_strings = _shared_strings(archive)
            sheet_path = _manifest_sheet_path(archive)
            try:
                sheet = ET.fromstring(archive.read(sheet_path))
            except ET.ParseError as exc:
                raise ManifestError(
                    f"cannot parse Manifest worksheet {sheet_path}: {exc}"
                ) from exc
    except (BadZipFile, OSError) as exc:
        raise ManifestError(f"cannot read XLSX {path}: {exc}") from exc

    namespace = {"x": MAIN_NS}
    indexed_rows: dict[int, list[str]] = {}
    for row in sheet.findall(".//x:sheetData/x:row", namespace):
        try:
            row_number = int(row.get("r", ""))
        except ValueError as exc:
            raise ManifestError(f"invalid Excel row number: {row.get('r')!r}") from exc
        if row_number in indexed_rows:
            raise ManifestError(f"duplicate Excel row number: {row_number}")
        values = [""] * len(HEADERS)
        occupied: set[int] = set()
        for cell in row.findall("x:c", namespace):
            reference = cell.get("r", "")
            column = _column_index(reference)
            cell_row = int(CELL_REFERENCE_RE.fullmatch(reference).group(2))  # type: ignore[union-attr]
            if cell_row != row_number:
                raise ManifestError(
                    f"cell {reference} is stored in Excel row {row_number}"
                )
            if column >= len(HEADERS):
                if _cell_value(cell, shared_strings) != "":
                    raise ManifestError(
                        f"unexpected nonempty cell outside column L: {reference}"
                    )
                continue
            if column in occupied:
                raise ManifestError(f"duplicate Excel cell: {reference}")
            occupied.add(column)
            values[column] = _cell_value(cell, shared_strings)
        indexed_rows[row_number] = values

    if not indexed_rows or 1 not in indexed_rows:
        raise ManifestError("Manifest worksheet must have its header in Excel row 1")
    nonempty_rows = [number for number, values in indexed_rows.items() if any(values)]
    if nonempty_rows != sorted(nonempty_rows):
        raise ManifestError("Manifest worksheet rows are not in ascending order")
    return [indexed_rows[number] for number in sorted(indexed_rows) if any(indexed_rows[number])]


def _read_tsv_rows(path: Path) -> list[list[str]]:
    try:
        with path.open("r", encoding="utf-8-sig", newline="") as handle:
            rows = list(csv.reader(handle, delimiter="\t", strict=True))
    except (OSError, UnicodeError, csv.Error) as exc:
        raise ManifestError(f"cannot read TSV {path}: {exc}") from exc
    if not rows:
        raise ManifestError(f"manifest TSV is empty: {path}")
    for number, row in enumerate(rows, start=1):
        if len(row) != len(HEADERS):
            raise ManifestError(
                f"TSV row {number} has {len(row)} columns; expected {len(HEADERS)}"
            )
    return rows


def load_manifest(path: os.PathLike[str] | str) -> list[dict[str, str]]:
    """Load the Manifest sheet or a TSV while retaining fixed column positions."""

    manifest_path = Path(path)
    suffix = manifest_path.suffix.lower()
    if suffix == ".xlsx":
        rows = _read_xlsx_rows(manifest_path)
    elif suffix in {".tsv", ".txt"}:
        rows = _read_tsv_rows(manifest_path)
    else:
        raise ManifestError(
            f"unsupported manifest extension {manifest_path.suffix!r}; use .xlsx or .tsv"
        )
    if tuple(rows[0]) != HEADERS:
        raise ManifestError(
            "manifest columns must appear in their canonical A:L positions;\n"
            f"expected: {list(HEADERS)!r}\nobserved: {rows[0]!r}"
        )
    return [dict(zip(HEADERS, row)) for row in rows[1:]]


def _duplicates(values: Iterable[object]) -> list[object]:
    counts = Counter(values)
    return sorted(value for value, count in counts.items() if count > 1)


def _positive_integer(value: str, label: str, errors: list[str]) -> int | None:
    if not re.fullmatch(r"[1-9][0-9]*", value):
        errors.append(f"{label} must be a positive integer, observed {value!r}")
        return None
    return int(value)


def validate_manifest(records: Sequence[Mapping[str, str]]) -> None:
    """Assert the fixed study design and all manifest-level exclusion rules."""

    errors: list[str] = []
    if len(records) != 61:
        errors.append(f"expected 61 samples, observed {len(records)}")

    parsed_orders: list[int] = []
    parsed_source_rows: list[int] = []
    for row_number, record in enumerate(records, start=2):
        missing_keys = [header for header in HEADERS if header not in record]
        if missing_keys:
            errors.append(f"row {row_number}: missing columns {missing_keys!r}")
            continue
        for header in HEADERS:
            value = record[header]
            if value == "":
                errors.append(f"row {row_number}: {header} is empty")
            elif value != value.strip():
                errors.append(
                    f"row {row_number}: {header} has leading/trailing whitespace"
                )
        order = _positive_integer(record["Order"], f"row {row_number} Order", errors)
        source_row = _positive_integer(
            record["Original source row"],
            f"row {row_number} Original source row",
            errors,
        )
        if order is not None:
            parsed_orders.append(order)
        if source_row is not None:
            parsed_source_rows.append(source_row)

        deme = record["Deme"]
        country = record["Country code"]
        arrangement = record["Arrangement"]
        if deme not in POPULATION_ID:
            errors.append(f"row {row_number}: unsupported deme {deme!r}")
        if country not in COUNTRY_DEME:
            errors.append(f"row {row_number}: unsupported country code {country!r}")
        elif COUNTRY_DEME[country] != deme:
            errors.append(
                f"row {row_number}: country {country} belongs to "
                f"{COUNTRY_DEME[country]}, not {deme}"
            )
        if arrangement not in {"ST", "INV"}:
            errors.append(f"row {row_number}: ambiguous arrangement {arrangement!r}")
        if record["In(3R)P raw"] not in {"ST", "INV"}:
            errors.append(
                f"row {row_number}: ambiguous In(3R)P call "
                f"{record['In(3R)P raw']!r}"
            )
        elif record["In(3R)P raw"] != arrangement:
            errors.append(
                f"row {row_number}: arrangement {arrangement!r} disagrees with "
                f"In(3R)P raw {record['In(3R)P raw']!r}"
            )
        if record["In(3R)K raw"] != "ST":
            errors.append(
                f"row {row_number}: prohibited/ambiguous In(3R)K call "
                f"{record['In(3R)K raw']!r}"
            )
        represented_arms = [
            arm.strip() for arm in record["Focal genome represented"].split(",")
        ]
        if "3R" not in represented_arms:
            errors.append(f"row {row_number}: focal 3R sequence is not represented")
        genome_type = record["Genome type"]
        if genome_type not in {"haploid_embryo", "homozygous_chromosome_line"}:
            errors.append(f"row {row_number}: unsupported genome type {genome_type!r}")

        accessions = [item.strip() for item in record["SRA Accession"].split(",")]
        if any(not ACCESSION_RE.fullmatch(item) for item in accessions):
            errors.append(
                f"row {row_number}: invalid SRR/SRX provenance field "
                f"{record['SRA Accession']!r}"
            )

    if parsed_orders != list(range(1, len(records) + 1)):
        errors.append(
            "Order must be the consecutive sequence 1..N in manifest row order; "
            f"observed {parsed_orders!r}"
        )
    if len(parsed_source_rows) == len(records):
        duplicates = _duplicates(parsed_source_rows)
        if duplicates:
            errors.append(f"duplicate Original source row values: {duplicates!r}")

    for label, values in (
        ("Stock ID", [record.get("Stock ID", "") for record in records]),
        ("Library ID", [record.get("Library ID", "") for record in records]),
        (
            "stock/library pair",
            [
                (record.get("Stock ID", ""), record.get("Library ID", ""))
                for record in records
            ],
        ),
    ):
        duplicates = _duplicates(values)
        if duplicates:
            errors.append(f"duplicate {label} values: {duplicates!r}")

    individual_accessions = [
        accession.strip()
        for record in records
        for accession in record.get("SRA Accession", "").split(",")
        if accession.strip()
    ]
    duplicate_accessions = _duplicates(individual_accessions)
    if duplicate_accessions:
        errors.append(f"duplicate SRR/SRX accessions: {duplicate_accessions!r}")

    group_counts = Counter(
        (record.get("Deme", ""), record.get("Arrangement", ""))
        for record in records
    )
    if dict(group_counts) != EXPECTED_GROUP_COUNTS:
        errors.append(
            f"deme/arrangement counts differ from the study design: "
            f"expected {EXPECTED_GROUP_COUNTS!r}, observed {dict(group_counts)!r}"
        )
    country_counts = Counter(
        (record.get("Country code", ""), record.get("Arrangement", ""))
        for record in records
    )
    if dict(country_counts) != EXPECTED_COUNTRY_COUNTS:
        errors.append(
            f"country/arrangement composition differs from the authoritative "
            f"manifest: expected {EXPECTED_COUNTRY_COUNTS!r}, "
            f"observed {dict(country_counts)!r}"
        )

    homozygous_lines = {
        record.get("Stock ID", ""): record.get("Arrangement", "")
        for record in records
        if record.get("Genome type") == "homozygous_chromosome_line"
    }
    if homozygous_lines != EXPECTED_HOMOZYGOUS_LINES:
        errors.append(
            "homozygous-chromosome-line set differs from the study design: "
            f"expected {EXPECTED_HOMOZYGOUS_LINES!r}, observed {homozygous_lines!r}"
        )
    if any(
        record.get("Deme") == "Zambia"
        and record.get("Genome type") != "haploid_embryo"
        for record in records
    ):
        errors.append("all Zambia samples must be haploid embryos")

    # The manifest records first-eligible selection in original spreadsheet order.
    for cohort, cohort_records in (
        (
            "Zambia ST",
            [
                record
                for record in records
                if record.get("Deme") == "Zambia"
                and record.get("Arrangement") == "ST"
            ],
        ),
        (
            "Zambia INV",
            [
                record
                for record in records
                if record.get("Deme") == "Zambia"
                and record.get("Arrangement") == "INV"
            ],
        ),
        (
            "West Africa",
            [record for record in records if record.get("Deme") == "West Africa"],
        ),
    ):
        source_values = [
            int(record["Original source row"])
            for record in cohort_records
            if re.fullmatch(r"[1-9][0-9]*", record.get("Original source row", ""))
        ]
        if len(source_values) == len(cohort_records) and source_values != sorted(source_values):
            errors.append(f"{cohort} samples are not in original source-row order")

    if errors:
        raise ManifestError(
            f"manifest validation failed with {len(errors)} error(s):\n- "
            + "\n- ".join(errors)
        )


def _atomic_write_tsv(
    path: Path, header: Sequence[str], rows: Iterable[Sequence[object]]
) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary_name: str | None = None
    try:
        with tempfile.NamedTemporaryFile(
            "w",
            encoding="utf-8",
            newline="",
            dir=path.parent,
            prefix=f".{path.name}.",
            suffix=".tmp",
            delete=False,
        ) as handle:
            temporary_name = handle.name
            writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
            writer.writerow(header)
            writer.writerows(rows)
        os.replace(temporary_name, path)
    except OSError as exc:
        if temporary_name is not None:
            try:
                os.unlink(temporary_name)
            except OSError:
                pass
        raise ManifestError(f"cannot write {path}: {exc}") from exc


def write_outputs(
    records: Sequence[Mapping[str, str]],
    canonical_path: os.PathLike[str] | str,
    sample_qc_path: os.PathLike[str] | str,
    country_composition_path: os.PathLike[str] | str,
) -> None:
    """Write deterministic downstream inputs after successful validation."""

    validate_manifest(records)
    _atomic_write_tsv(
        Path(canonical_path),
        HEADERS,
        ([record[header] for header in HEADERS] for record in records),
    )

    sample_qc_header = (
        "population_id",
        "deme",
        "arrangement",
        "n_samples",
        "expected_n_samples",
        "n_haploid_embryo",
        "n_homozygous_chromosome_line",
        "all_have_3R",
        "status",
    )
    sample_qc_rows = []
    for deme, arrangement in EXPECTED_GROUP_COUNTS:
        group = [
            record
            for record in records
            if record["Deme"] == deme and record["Arrangement"] == arrangement
        ]
        sample_qc_rows.append(
            (
                POPULATION_ID[deme],
                deme,
                arrangement,
                len(group),
                EXPECTED_GROUP_COUNTS[(deme, arrangement)],
                sum(record["Genome type"] == "haploid_embryo" for record in group),
                sum(
                    record["Genome type"] == "homozygous_chromosome_line"
                    for record in group
                ),
                str(
                    all(
                        "3R"
                        in [
                            arm.strip()
                            for arm in record["Focal genome represented"].split(",")
                        ]
                        for record in group
                    )
                ).lower(),
                "PASS",
            )
        )
    _atomic_write_tsv(Path(sample_qc_path), sample_qc_header, sample_qc_rows)

    country_header = (
        "population_id",
        "deme",
        "country_code",
        "arrangement",
        "n_samples",
    )
    country_counts = Counter(
        (record["Deme"], record["Country code"], record["Arrangement"])
        for record in records
    )
    country_rows = [
        (POPULATION_ID[deme], deme, country, arrangement, count)
        for (deme, country, arrangement), count in sorted(
            country_counts.items(),
            key=lambda item: (
                0 if item[0][0] == "Zambia" else 1,
                item[0][1],
                0 if item[0][2] == "ST" else 1,
            ),
        )
    ]
    _atomic_write_tsv(
        Path(country_composition_path), country_header, country_rows
    )


def parse_args(argv: Sequence[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Validate the fixed 61-sample DGN In(3R)P manifest."
    )
    parser.add_argument("manifest", type=Path, help="input .xlsx or canonical .tsv")
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=Path("results"),
        help="output directory (default: results)",
    )
    parser.add_argument(
        "--canonical-name",
        default="manifest.canonical.tsv",
        help="canonical manifest filename inside --output-dir",
    )
    parser.add_argument(
        "--sample-qc-name",
        default="sample_qc.tsv",
        help="group QC filename inside --output-dir",
    )
    parser.add_argument(
        "--country-composition-name",
        default="country_composition.tsv",
        help="country composition filename inside --output-dir",
    )
    return parser.parse_args(argv)


def main(argv: Sequence[str] | None = None) -> int:
    args = parse_args(argv)
    try:
        records = load_manifest(args.manifest)
        validate_manifest(records)
        write_outputs(
            records,
            args.output_dir / args.canonical_name,
            args.output_dir / args.sample_qc_name,
            args.output_dir / args.country_composition_name,
        )
    except ManifestError as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 2
    print(
        f"Validated {len(records)} samples; wrote canonical manifest and QC tables "
        f"to {args.output_dir}",
        file=sys.stderr,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
