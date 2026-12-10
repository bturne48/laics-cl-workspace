#!/usr/bin/env python3
"""Rejection ABC for a one-parameter LAiCS effective gene-flux grid.

Each scenario must hold the configured parameters fixed and scale every
configured between-arrangement flux rate by the same multiplier.  The input
statistics are the per-replicate CSV files written by
``plot_whole_inversion_replicate_distributions.py``.
"""

from __future__ import annotations

import argparse
import csv
import math
from collections import Counter, defaultdict
from pathlib import Path

import yaml


DEFAULT_CONFIG = Path(__file__).resolve().parents[1] / "SMC_input" / "abc_dros_gene_flux.yaml"


def get_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path, help="Completed gene-flux grid output directory.")
    parser.add_argument(
        "--config",
        type=Path,
        default=DEFAULT_CONFIG,
        help=f"ABC YAML configuration (default: {DEFAULT_CONFIG}).",
    )
    parser.add_argument(
        "--accept",
        type=float,
        default=0.05,
        help="Fraction of simulations to retain (default: 0.05).",
    )
    return parser.parse_args()


def finite_number(value, name: str, *, positive: bool = False) -> float:
    try:
        result = float(value)
    except (TypeError, ValueError) as error:
        raise ValueError(f"{name} must be numeric, got {value!r}.") from error
    if not math.isfinite(result):
        raise ValueError(f"{name} must be finite, got {value!r}.")
    if positive and result <= 0.0:
        raise ValueError(f"{name} must be positive, got {value!r}.")
    return result


def load_config(path: Path) -> dict:
    with path.open() as handle:
        config = yaml.safe_load(handle) or {}
    if not isinstance(config, dict):
        raise ValueError(f"ABC config must contain a mapping: {path}")

    parameter = config.get("parameter")
    if not isinstance(parameter, dict):
        raise ValueError("ABC config requires a 'parameter' mapping.")
    fixed = parameter.get("fixed")
    scaled = parameter.get("scaled")
    if not isinstance(fixed, dict) or not fixed:
        raise ValueError("ABC config parameter.fixed must be a nonempty mapping.")
    if not isinstance(scaled, dict) or not scaled:
        raise ValueError("ABC config parameter.scaled must be a nonempty mapping.")

    for name, value in fixed.items():
        finite_number(value, f"parameter.fixed.{name}")
    for name, value in scaled.items():
        finite_number(value, f"parameter.scaled.{name}", positive=True)

    observed = config.get("observed")
    if not isinstance(observed, dict) or not observed:
        raise ValueError("ABC config observed must be a nonempty mapping.")
    for name, value in observed.items():
        finite_number(value, f"observed.{name}", positive=True)

    held_out = config.get("held_out", {})
    if not isinstance(held_out, dict):
        raise ValueError("ABC config held_out must be a mapping.")
    for name, value in held_out.items():
        finite_number(value, f"held_out.{name}", positive=True)

    finite_number(
        config.get("summary_mutation_rate"),
        "summary_mutation_rate",
        positive=True,
    )
    return config


def abc_distance(row: dict, observed: dict[str, float]) -> float:
    errors = []
    for statistic, target in observed.items():
        if statistic not in row:
            raise ValueError(f"Simulation table is missing required column {statistic!r}.")
        simulated = finite_number(row[statistic], statistic)
        errors.append((simulated - target) / target)
    return math.sqrt(sum(error * error for error in errors) / len(errors))


def read_parameters(path: Path) -> dict:
    with path.open() as handle:
        parameters = yaml.safe_load(handle) or {}
    if not isinstance(parameters, dict):
        raise ValueError(f"Parameter file must contain a mapping: {path}")
    return parameters


def validate_fixed(parameters: dict, fixed: dict, path: Path) -> None:
    for name, expected_value in fixed.items():
        if name not in parameters:
            raise ValueError(f"{path} is missing fixed parameter {name!r}.")
        observed_value = finite_number(parameters[name], f"{path}:{name}")
        expected_value = float(expected_value)
        if not math.isclose(observed_value, expected_value, rel_tol=1e-12, abs_tol=0.0):
            raise ValueError(
                f"{path} changed fixed parameter {name}: "
                f"expected {expected_value:g}, found {observed_value:g}."
            )


def flux_multiplier(parameters: dict, scaled: dict, path: Path) -> tuple[float, dict]:
    ratios = []
    rates = {}
    for name, baseline_value in scaled.items():
        if name not in parameters:
            raise ValueError(f"{path} is missing scaled parameter {name!r}.")
        rate = finite_number(parameters[name], f"{path}:{name}")
        if rate < 0.0:
            raise ValueError(f"{path}:{name} must be nonnegative.")
        rates[name] = rate
        ratios.append(rate / float(baseline_value))

    multiplier = ratios[0]
    if not all(
        math.isclose(ratio, multiplier, rel_tol=1e-9, abs_tol=1e-15)
        for ratio in ratios[1:]
    ):
        details = ", ".join(
            f"{name}={ratio:.12g}x" for name, ratio in zip(scaled, ratios)
        )
        raise ValueError(
            f"{path} does not represent one common gene-flux multiplier: {details}."
        )
    return multiplier, rates


def read_simulations(run: Path, config: dict) -> list[dict]:
    fixed = config["parameter"]["fixed"]
    scaled = config["parameter"]["scaled"]
    observed = {
        name: finite_number(value, f"observed.{name}", positive=True)
        for name, value in config["observed"].items()
    }
    held_out = {
        name: finite_number(value, f"held_out.{name}", positive=True)
        for name, value in config.get("held_out", {}).items()
    }
    simulations = []

    stats_files = sorted(run.glob("*/whole_inversion_replicate_statistics.csv"))
    for stats_file in stats_files:
        scenario = stats_file.parent
        params_file = scenario / "task_0000" / "parameters.yaml"
        if not params_file.is_file():
            raise FileNotFoundError(f"Missing scenario parameters: {params_file}")
        parameters = read_parameters(params_file)
        validate_fixed(parameters, fixed, params_file)
        multiplier, rates = flux_multiplier(parameters, scaled, params_file)

        with stats_file.open(newline="") as handle:
            reader = csv.DictReader(handle)
            required = set(observed) | set(held_out)
            missing = sorted(required - set(reader.fieldnames or ()))
            if missing:
                raise ValueError(
                    f"{stats_file} is missing summary column(s): {', '.join(missing)}"
                )
            for row_number, row in enumerate(reader, start=2):
                result = {
                    "scenario": scenario.name,
                    "replicate": row.get("tree_file", str(row_number - 1)),
                    "gene_flux_multiplier": multiplier,
                    "distance": abc_distance(row, observed),
                }
                result.update({name: rates[name] for name in scaled})
                for name in observed:
                    result[name] = finite_number(row[name], f"{stats_file}:{row_number}:{name}")
                for name in held_out:
                    result[name] = finite_number(row[name], f"{stats_file}:{row_number}:{name}")
                simulations.append(result)

    if not stats_files:
        raise ValueError(
            "No */whole_inversion_replicate_statistics.csv files were found "
            f"under {run}."
        )
    if not simulations:
        raise ValueError(f"No simulation rows were found under {run}.")
    return simulations


def calculate_posterior(simulations: list[dict], accept_fraction: float):
    ranked = sorted(simulations, key=lambda row: row["distance"])
    number_accepted = max(1, round(len(ranked) * accept_fraction))
    accepted = ranked[:number_accepted]
    epsilon = accepted[-1]["distance"]

    simulated_by_value = Counter(row["gene_flux_multiplier"] for row in ranked)
    accepted_by_value = Counter(row["gene_flux_multiplier"] for row in accepted)
    distances_by_value = defaultdict(list)
    rates_by_value = {}
    for row in ranked:
        value = row["gene_flux_multiplier"]
        distances_by_value[value].append(row["distance"])
        rates_by_value[value] = {
            key: value
            for key, value in row.items()
            if key in {"HeterokaryotypicGeneConversionRate", "DoubleRecombinationRate"}
        }

    # Normalized acceptance rates implement a uniform prior over tested grid
    # points, even if scenarios contain unequal numbers of replicates.
    acceptance_rates = {
        value: accepted_by_value[value] / simulated_by_value[value]
        for value in simulated_by_value
    }
    total_rate = sum(acceptance_rates.values())

    results = []
    for value in sorted(simulated_by_value):
        distances = sorted(distances_by_value[value])
        row = {
            "gene_flux_multiplier": value,
            **rates_by_value[value],
            "simulations": simulated_by_value[value],
            "accepted": accepted_by_value[value],
            "acceptance_rate": acceptance_rates[value],
            "posterior_probability": (
                acceptance_rates[value] / total_rate if total_rate else 0.0
            ),
            "mean_distance": sum(distances) / len(distances),
            "median_distance": distances[len(distances) // 2],
        }
        results.append(row)
    return results, accepted, number_accepted, epsilon


def write_rows(path: Path, rows: list[dict]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    args = get_args()
    if not 0.0 < args.accept <= 1.0:
        raise ValueError("--accept must be greater than 0 and no greater than 1.")
    run = args.run.resolve()
    config_path = args.config.resolve()
    config = load_config(config_path)
    simulations = read_simulations(run, config)
    results, accepted, number_accepted, epsilon = calculate_posterior(
        simulations, args.accept
    )

    percent = str(args.accept * 100).rstrip("0").rstrip(".").replace(".", "p")
    prefix = str(config.get("output_prefix", "abc_gene_flux"))
    posterior_path = run / f"{prefix}_{percent}pct.csv"
    accepted_path = run / f"{prefix}_{percent}pct_accepted.csv"
    write_rows(posterior_path, results)
    write_rows(accepted_path, accepted)

    print(f"Simulations: {len(simulations):,}")
    print(f"Accepted: {number_accepted:,} ({args.accept:.1%})")
    print(f"Epsilon: {epsilon:.6f}")
    print(
        "Declared summary mutation rate: "
        f"{float(config['summary_mutation_rate']):.6g} per site per generation"
    )
    print("Used: " + ", ".join(config["observed"]))
    held_out = config.get("held_out", {})
    print("Held out: " + (", ".join(held_out) if held_out else "none"))
    print()
    print("flux_multiplier\taccepted\tposterior")
    for row in results:
        print(
            f'{row["gene_flux_multiplier"]:.12g}\t{row["accepted"]}\t'
            f'{row["posterior_probability"]:.4f}'
        )
    if held_out:
        print()
        print("Held-out checks among accepted simulations:")
        for statistic, target in held_out.items():
            values = [row[statistic] for row in accepted]
            print(
                f"{statistic}: accepted mean={sum(values) / len(values):.9g}; "
                f"empirical={float(target):.9g}"
            )
    print()
    print(f"Posterior CSV: {posterior_path}")
    print(f"Accepted simulations CSV: {accepted_path}")


if __name__ == "__main__":
    main()
