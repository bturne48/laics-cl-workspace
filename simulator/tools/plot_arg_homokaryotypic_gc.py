#!/usr/bin/env python3
"""Plot ARG homo- and heterokaryotypic gene-conversion validation."""

import argparse
import csv
from collections import defaultdict
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


HOMO = "gc_homokaryotypic"
HETERO = "gc_heterokaryotypic"
COLORS = {HOMO: "#4477AA", HETERO: "#EE7733"}


def parse_args():
    parser = argparse.ArgumentParser(
        description="Compare observed and expected ARG GC donor arrangements."
    )
    parser.add_argument(
        "input",
        type=Path,
        help="arg_recombination_events.csv or the directory containing it",
    )
    parser.add_argument("--left", type=float, required=True, help="Inversion left edge (bp)")
    parser.add_argument("--right", type=float, required=True, help="Inversion right edge (bp)")
    parser.add_argument("--tract-length", type=float, default=200.0)
    parser.add_argument("--bins", type=int, default=30)
    parser.add_argument(
        "--before-generation",
        type=float,
        help="Only plot events before this generation (for example, inversion age)",
    )
    parser.add_argument("--output", type=Path)
    parser.add_argument(
        "--title",
        default="ARG homokaryotypic gene-conversion validation",
    )
    return parser.parse_args()


def read_events(path):
    required = {
        "replicate",
        "generation",
        "event_type",
        "carrier_arrangement",
        "partner_arrangement",
        "same_arrangement_frequency",
        "bp1_bp",
        "bp2_bp",
        "tract_length_bp",
    }
    events = []
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle)
        missing = required.difference(reader.fieldnames or [])
        if missing:
            raise ValueError(f"Missing CSV columns: {', '.join(sorted(missing))}")
        for row in reader:
            event_type = row["event_type"].strip().lower()
            if event_type not in {HOMO, HETERO}:
                continue
            events.append(
                {
                    "replicate": int(row["replicate"]),
                    "generation": float(row["generation"]),
                    "type": event_type,
                    "carrier": row["carrier_arrangement"].strip().lower(),
                    "partner": row["partner_arrangement"].strip().lower(),
                    "same_frequency": float(row["same_arrangement_frequency"]),
                    "start": float(row["bp1_bp"]),
                    "end": float(row["bp2_bp"]),
                    "length": float(row["tract_length_bp"]),
                }
            )
    return events


def main():
    args = parse_args()
    if args.right <= args.left:
        raise SystemExit("--right must be greater than --left")

    csv_path = args.input
    if csv_path.is_dir():
        csv_path = csv_path / "arg_recombination_events.csv"
    if not csv_path.is_file():
        raise SystemExit(f"Input CSV not found: {csv_path}")

    all_events = read_events(csv_path)
    if not all_events:
        raise SystemExit(f"No homo- or heterokaryotypic GC events found in {csv_path}")
    replicate_count = max(event["replicate"] for event in all_events) + 1
    events = all_events
    if args.before_generation is not None:
        events = [
            event for event in events
            if event["generation"] < args.before_generation
        ]
    if not events:
        raise SystemExit("No GC events remain after applying the generation filter")

    by_carrier = defaultdict(list)
    for event in events:
        by_carrier[event["carrier"]].append(event)

    carrier_order = [name for name in ("standard", "inverted") if by_carrier[name]]
    x = np.arange(len(carrier_order), dtype=float)
    width = 0.58

    observed_homo = []
    expected_homo = []
    counts = []
    for carrier in carrier_order:
        rows = by_carrier[carrier]
        observed_homo.append(sum(r["type"] == HOMO for r in rows) / len(rows))
        expected_homo.append(np.mean([r["same_frequency"] for r in rows]))
        counts.append(len(rows))

    observed_homo = np.asarray(observed_homo)
    expected_homo = np.asarray(expected_homo)

    arrangement_frequencies = {}
    for carrier, expected in zip(carrier_order, expected_homo):
        arrangement_frequencies[carrier] = expected

    standard_frequency = arrangement_frequencies.get("standard")
    inverted_frequency = arrangement_frequencies.get("inverted")
    if standard_frequency is None and inverted_frequency is not None:
        standard_frequency = 1.0 - inverted_frequency
    if inverted_frequency is None and standard_frequency is not None:
        inverted_frequency = 1.0 - standard_frequency

    fig, ax = plt.subplots(figsize=(7.2, 5.5))
    ax.bar(x, observed_homo, width, color=COLORS[HOMO], label="Same arrangement (homo-GC)")
    ax.bar(
        x,
        1.0 - observed_homo,
        width,
        bottom=observed_homo,
        color=COLORS[HETERO],
        label="Opposite arrangement (hetero-GC)",
    )

    # Mark the expected homo-GC fraction without dedicating a second bar to it.
    for xpos, expected, observed in zip(x, expected_homo, observed_homo):
        ax.hlines(
            expected,
            xpos - width / 2 - 0.05,
            xpos + width / 2 + 0.05,
            colors="black",
            linestyles="--",
            linewidth=1.8,
            zorder=4,
        )
        ax.text(
            xpos + width / 2 + 0.08,
            expected,
            f"expected {expected:.0%}",
            va="center",
            ha="left",
            fontsize=9,
        )
        ax.text(
            xpos,
            observed / 2,
            f"{observed:.1%}",
            ha="center",
            va="center",
            color="white",
            fontweight="bold",
        )
        ax.text(
            xpos,
            observed + (1.0 - observed) / 2,
            f"{1.0 - observed:.1%}",
            ha="center",
            va="center",
            color="white",
            fontweight="bold",
        )

    ax.set_xticks(x, [f"{carrier.capitalize()} focal\n{count:,} GC events"
                      for carrier, count in zip(carrier_order, counts)])
    ax.set_ylim(0, 1)
    ax.set_ylabel("Fraction of GC events")
    ax.set_title("Observed GC donor arrangement")
    ax.legend(frameon=False, loc="upper right")
    ax.set_xlim(-0.55, len(carrier_order) - 0.25)

    context_errors = sum(
        (r["type"] == HOMO and r["carrier"] != r["partner"])
        or (r["type"] == HETERO and r["carrier"] == r["partner"])
        for r in events
    )
    interval_errors = sum(
        r["start"] < args.left
        or r["end"] > args.right + 0.01
        or r["end"] <= r["start"]
        or r["length"] > args.tract_length + 0.01
        for r in events
    )
    truncated = sum(r["length"] < args.tract_length - 0.01 for r in events)

    frequency_text = ""
    if inverted_frequency is not None:
        frequency_text = (
            f"\n$f_{{\\mathrm{{inv}}}} = {inverted_frequency:.2f}$; "
            f"{replicate_count:,} replicates"
        )
        if args.before_generation is not None:
            frequency_text += f"; events at $t < {args.before_generation:g}$"
    fig.suptitle(args.title + frequency_text)
    fig.subplots_adjust(bottom=0.15, top=0.82, right=0.86)
    output = args.output or csv_path.with_name("arg_homokaryotypic_gc_validation.png")
    output.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output, dpi=220, bbox_inches="tight")
    plt.close(fig)

    print(f"GC events: {len(events):,}")
    print(f"Homo-GC events: {sum(r['type'] == HOMO for r in events):,}")
    print(f"Hetero-GC events: {sum(r['type'] == HETERO for r in events):,}")
    print(f"Incorrect donor contexts: {context_errors:,}")
    print(f"Invalid tract intervals: {interval_errors:,}")
    print(f"Boundary-truncated tracts: {truncated:,}")
    print(f"Wrote {output}")


if __name__ == "__main__":
    main()
