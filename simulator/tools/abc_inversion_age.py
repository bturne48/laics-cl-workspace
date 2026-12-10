#!/usr/bin/env python3
"""Simple rejection ABC for a LAiCS inversion-age grid."""

import argparse
import csv
import math
from collections import Counter, defaultdict
from pathlib import Path

import yaml


# empirical values that respond to inversion age
# pi ST is held out as a check of overall model fit
EMPIRICAL = {
    "pender_pi_inv": 0.003411797943,
    "pender_dxy_st_inv": 0.013474286886,
    "saturna_pi_inv": 0.003131855008,
    "saturna_dxy_st_inv": 0.013444358339,
}


def get_args():
    parser = argparse.ArgumentParser(
        description="Run rejection ABC on a completed LAiCS inversion-age grid."
    )
    parser.add_argument("run", type=Path, help="Grid-search output directory.")
    parser.add_argument(
        "--accept",
        type=float,
        default=0.05,
        help="Fraction of simulations to retain (default: 0.05).",
    )
    return parser.parse_args()

# calculate the distance between a simulation and the empirical values
def abc_distance(row):
    # root mean square of the relative errors across the five summaries
    errors = []
    for statistic, observed in EMPIRICAL.items():
        simulated = float(row[statistic])
        errors.append((simulated - observed) / observed)
    return math.sqrt(sum(error * error for error in errors) / len(errors))


# read the simulations from the grid-search output directory
def read_simulations(run):
    simulations = []

    for stats_file in sorted(run.glob("*/whole_inversion_replicate_statistics.csv")):
        scenario = stats_file.parent
        params_file = scenario / "task_0000" / "parameters.yaml"

        with params_file.open() as infile:
            age = int(yaml.safe_load(infile)["InversionAge"])

        with stats_file.open() as infile:
            for row in csv.DictReader(infile):
                simulations.append({
                    "age": age,
                    "distance": abc_distance(row),
                })

    if not simulations:
        raise ValueError(
            "No whole_inversion_replicate_statistics.csv files were found."
        )

    return simulations


# calculate the posterior probabilities of the tested ages
def calculate_posterior(simulations, accept_fraction):
    simulations.sort(key=lambda row: row["distance"])
    number_accepted = max(1, round(len(simulations) * accept_fraction))
    accepted = simulations[:number_accepted]
    epsilon = accepted[-1]["distance"]

    simulated_by_age = Counter(row["age"] for row in simulations)
    accepted_by_age = Counter(row["age"] for row in accepted)
    distances_by_age = defaultdict(list)

    for row in simulations:
        distances_by_age[row["age"]].append(row["distance"])

    # uniform prior over the tested ages
    acceptance_rates = {
        age: accepted_by_age[age] / simulated_by_age[age]
        for age in simulated_by_age
    }
    total_rate = sum(acceptance_rates.values())

    results = []
    for age in sorted(simulated_by_age):
        posterior = acceptance_rates[age] / total_rate if total_rate else 0.0
        distances = distances_by_age[age]
        results.append({
            "age": age,
            "simulations": simulated_by_age[age],
            "accepted": accepted_by_age[age],
            "acceptance_rate": acceptance_rates[age],
            "posterior_probability": posterior,
            "mean_distance": sum(distances) / len(distances),
        })

    return results, number_accepted, epsilon


def write_results(path, results):
    with path.open("w", newline="") as outfile:
        writer = csv.DictWriter(outfile, fieldnames=results[0].keys())
        writer.writeheader()
        writer.writerows(results)


args = get_args()
run = args.run.resolve()

if not 0 < args.accept <= 1:
    raise ValueError("--accept must be greater than 0 and no greater than 1.")

simulations = read_simulations(run)
results, number_accepted, epsilon = calculate_posterior(
    simulations,
    args.accept,
)

percent = str(args.accept * 100).rstrip("0").rstrip(".").replace(".", "p")
csv_path = run / f"abc_inversion_age_{percent}pct.csv"
write_results(csv_path, results)

print(f"Simulations: {len(simulations):,}")
print(f"Accepted: {number_accepted:,} ({args.accept:.1%})")
print(f"Epsilon: {epsilon:.6f}")
print("Used: Pender and Saturna pi INV and dXY")
print("Held out: Pender and Saturna pi ST")
print()
print("age\taccepted\tposterior")
for row in results:
    print(
        f'{row["age"]}\t{row["accepted"]}\t'
        f'{row["posterior_probability"]:.4f}'
    )
print()
print(f"CSV: {csv_path}")
