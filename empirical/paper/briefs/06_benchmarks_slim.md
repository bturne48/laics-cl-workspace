# Brief 06: Benchmarks and SLiM comparison (Results 2.2 and 2.4)

Read `00_shared_context.md` first.

**Prerequisites:** briefs 01 and 02 are done, so the semantics are settled
and validated.

## Goal

1. Show that LAICS matches a forward-time simulator in matched scenarios
   (Results 2.2).
2. Measure runtime and memory scaling, and compare with SLiM
   (Results 2.4).

## Background

- The user's original idea was "LAICS inside the inversion, SLiM outside."
  For flanking sequence, msprime is the coalescent tool, not SLiM. Either way,
  simulating the flanks separately loses linkage across the breakpoints,
  which is where the empirical 1-Mb flank data show signal. Recommendation:
  compare inside the inversion only. Use SLiM as an independent forward-time
  check and as the runtime comparator.
- No SLiM work exists yet, and SLiM is not installed. Ask before installing
  (e.g. from conda-forge).
- Runtime data points so far:
  - deer mice (4.5 Mb, small island Ne): about 2.5 min per 31 replicates
  - fly (8.3 Mb, N_c 3.05M, 40 samples): about 2h45m and 3.1 GB per 312
    replicates
  - one CPU per task in both cases

## SLiM model design

- Inversion: a `recombination()` callback that suppresses crossovers within
  the inversion in heterokaryotypes. The SLiM manual has an inversion recipe
  to start from.
- Gene conversion: `initializeGeneConversion()`.
- Double crossovers: these arise mechanistically if the callback allows an
  even number of crossovers inside the inversion. Compare the resulting
  exchange profile with LAICS's triangular DR profile. Differences are a
  finding to describe, not something to tune away.
- Frequency: LAICS fixes the arrangement frequency from origin to present.
  SLiM needs selection to hold it near the target, for example
  negative frequency dependence on an inversion marker.
  - LAICS also assumes frequency p from the origin onward, while SLiM has an
    establishment phase. Use ages much longer than establishment time.
- Scale: use reduced N (about 1e3–1e4) with all rates rescaled, and record
  the scaling factor.
- Statistics, from the outline: TMRCA, π, dXY, FST, r².
  - SNP-based statistics need mutations overlaid on LAICS trees. Use
    msprime `sim_mutations`, which requires installing msprime.
  - Apply the same filters to both simulators.

## Benchmarks

- Axes: sample size, inversion length, N, flux rates, and demographic
  complexity (number of demes and epochs).
- Measure wall time and MaxRSS from Slurm `sacct`, with one CPU per task.
  Include tree writing in the timings.
- Comparators:
  - LAICS vs SLiM at matched scenarios
  - LAICS vs msprime with no inversion, as a lower bound
- Keep summaries only; delete or never write the trees, as configured.

## Done when

- Scripts and result tables exist, along with draft Figures 3 (LAICS vs SLiM)
  and 5 (scaling).
- There is a short list of conditions where the SMC approximation diverges
  from forward-time results.
