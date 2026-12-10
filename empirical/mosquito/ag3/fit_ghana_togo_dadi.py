#!/usr/bin/env python3
"""Fit a minimal Ghana--Togo split-with-symmetric-migration dadi model."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sfs", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--projection", type=int, default=80)
    parser.add_argument("--starts", type=int, default=20)
    parser.add_argument("--maxiter", type=int, default=300)
    parser.add_argument("--seed", type=int, default=20261018)
    parser.add_argument("--mutation-rate", type=float, default=3.5e-9)
    parser.add_argument("--generations-per-year", type=float, default=11.0)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    if args.projection < 4 or args.starts < 1:
        raise ValueError("Projection must be at least 4 and starts must be positive.")

    import dadi

    args.out.mkdir(parents=True, exist_ok=True)
    source = np.load(args.sfs)
    raw = np.asarray(source["spectrum"], dtype=float)
    raw_sample_sizes = np.asarray(source["sample_sizes"], dtype=int)
    pop_ids = [str(value) for value in source["population_ids"]]
    sequence_length = int(source["accessible_neutral_bases"])
    projections = [args.projection, args.projection]
    if np.any(np.asarray(projections) > raw_sample_sizes):
        raise ValueError(
            f"Projection {projections} exceeds raw sample sizes {raw_sample_sizes.tolist()}."
        )

    # Reference/alternate orientation is arbitrary for demographic inference.
    # Project first, then fold, so the analysis does not require ancestral states.
    data_full = dadi.Spectrum(raw, pop_ids=pop_ids)
    data = data_full.project(projections).fold()
    data.pop_ids = pop_ids
    data.to_file(str(args.out / "ghana_togo_folded_projected.fs"))

    model_func = dadi.Numerics.make_extrap_log_func(
        dadi.Demographics2D.split_mig
    )
    grid_points = [args.projection + 10, args.projection + 20, args.projection + 30]
    initial = np.asarray([1.0, 1.0, 0.1, 1.0])
    lower = [0.01, 0.01, 1e-4, 1e-5]
    upper = [100.0, 100.0, 20.0, 100.0]

    records: list[dict[str, float | int]] = []
    for run in range(args.starts):
        np.random.seed(args.seed + run)
        p0 = dadi.Misc.perturb_params(
            initial, fold=3, lower_bound=lower, upper_bound=upper
        )
        print(
            f"Optimization {run + 1}/{args.starts}; start={np.asarray(p0)}",
            flush=True,
        )
        try:
            popt = dadi.Inference.optimize_log(
                p0,
                data,
                model_func,
                grid_points,
                lower_bound=lower,
                upper_bound=upper,
                maxiter=args.maxiter,
                verbose=0,
            )
            model = model_func(popt, data.sample_sizes, grid_points)
            ll = float(dadi.Inference.ll_multinom(model, data))
            theta = float(dadi.Inference.optimal_sfs_scaling(model, data))
            nu_ghana, nu_togo, split_scaled, migration_scaled = map(float, popt)
            record: dict[str, float | int] = {
                "run": run + 1,
                "seed": args.seed + run,
                "log_likelihood": ll,
                "theta": theta,
                "nu_ghana": nu_ghana,
                "nu_togo": nu_togo,
                "split_scaled_2Nref": split_scaled,
                "migration_scaled_2Nref_m": migration_scaled,
            }
        except Exception as error:
            print(f"Optimization {run + 1} failed: {error}", flush=True)
            record = {
                "run": run + 1,
                "seed": args.seed + run,
                "log_likelihood": np.nan,
                "theta": np.nan,
                "nu_ghana": np.nan,
                "nu_togo": np.nan,
                "split_scaled_2Nref": np.nan,
                "migration_scaled_2Nref_m": np.nan,
            }
        records.append(record)
        pd.DataFrame(records).to_csv(
            args.out / "optimization_runs.tsv", sep="\t", index=False
        )

    results = pd.DataFrame(records).dropna(subset=["log_likelihood"])
    if results.empty:
        raise RuntimeError("All dadi optimization starts failed.")
    results = results.sort_values("log_likelihood", ascending=False)
    results.to_csv(args.out / "optimization_runs.tsv", sep="\t", index=False)
    best = results.iloc[0]

    nref = float(best["theta"]) / (4 * args.mutation_rate * sequence_length)
    split_generations = 2 * nref * float(best["split_scaled_2Nref"])
    migration_per_generation = float(
        best["migration_scaled_2Nref_m"]
    ) / (2 * nref)
    best_parameters = {
        "model": "dadi.Demographics2D.split_mig",
        "description": (
            "Instantaneous split into constant-size Ghana and Togo demes with "
            "continuous symmetric migration"
        ),
        "population_order": pop_ids,
        "projection_chromosomes_per_population": args.projection,
        "grid_points": grid_points,
        "optimization_starts": args.starts,
        "best_log_likelihood": float(best["log_likelihood"]),
        "theta": float(best["theta"]),
        "accessible_neutral_sequence_length": sequence_length,
        "mutation_rate_per_base_per_generation": args.mutation_rate,
        "generations_per_year": args.generations_per_year,
        "scaled_parameters": {
            "nu_ghana": float(best["nu_ghana"]),
            "nu_togo": float(best["nu_togo"]),
            "T_in_2Nref_generations": float(best["split_scaled_2Nref"]),
            "m_in_2Nref_times_fraction_per_generation": float(
                best["migration_scaled_2Nref_m"]
            ),
        },
        "physical_interpretation": {
            "Nref": nref,
            "Ne_ghana": nref * float(best["nu_ghana"]),
            "Ne_togo": nref * float(best["nu_togo"]),
            "split_generations": split_generations,
            "split_years": split_generations / args.generations_per_year,
            "symmetric_migration_fraction_per_generation": migration_per_generation,
        },
        "scope_warning": (
            "Point calibration only. Block-bootstrap uncertainty and alternative "
            "models have not yet been evaluated."
        ),
    }
    (args.out / "best_fit.json").write_text(
        json.dumps(best_parameters, indent=2) + "\n"
    )

    popt = [
        float(best["nu_ghana"]),
        float(best["nu_togo"]),
        float(best["split_scaled_2Nref"]),
        float(best["migration_scaled_2Nref_m"]),
    ]
    best_model = model_func(popt, data.sample_sizes, grid_points)
    scaled_model = best_model * float(best["theta"])
    np.savez_compressed(
        args.out / "observed_and_best_model_sfs.npz",
        observed=np.asarray(np.ma.filled(data, np.nan)),
        expected=np.asarray(np.ma.filled(scaled_model, np.nan)),
        projection=np.asarray(projections),
    )
    print(json.dumps(best_parameters, indent=2), flush=True)


if __name__ == "__main__":
    main()
