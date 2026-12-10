# Brief 02: Validation against theory and msprime (Results 2.1)

Read `00_shared_context.md` first.

## Goal

Show that LAICS reproduces analytical expectations and msprime wherever they
overlap, and produce the data for Figure 2. Doing this early is the best way
to catch any disagreement with Guerrero's earlier work while it is still a
debugging question.

**Prerequisite:** the size-unit fix from brief 01 is committed. Below,
N_c means chromosome copies (2 × the Demes size).

## Key references

- Guerrero, Rousset & Kirkpatrick 2012 (https://doi.org/10.1098/rstb.2011.0246)
- Peischl et al. 2013 (https://doi.org/10.1038/hdy.2013.38)
- Rousset, Kirkpatrick & Guerrero 2014, *TPB* (https://doi.org/10.1016/j.tpb.2014.07.005)
- Ask the user whether Rafael has the original Peischl SMC program, for a
  direct comparison.

## Tasks

### 0. Pin down flux units (do this first)

Work out what per-site, per-generation probability φ(x) of switching
arrangement is implied by `HeterokaryotypicGeneConversionRate`, `TractSize`,
and `DoubleRecombinationRate`. Do this separately for SMC and ARG.

- SMC: `computeTotalG_SMC`, `makeGeneFluxSegment_SMC`, and
  `triangleHeightAtX_SMC` in `src/simulate_smc.cpp` (~L119–225).
- ARG: `src/poisevents.cpp` ~L170–200. Note that homokaryotypic GC there is
  multiplied by `inversionLengthBp`.

Confirm your derivation with a single-site pairwise TMRCA simulation. The
paper's Methods need this, and the fly handoff lists it as open.

### 1. Flux-free limits

Set all three flux rates to 0. Use one population, a fixed inverted frequency
p, and inversion age T. These expectations come from reading the code; derive
or confirm them independently.

- INV–INV: E = N_c·p·(1 − e^(−T/(N_c·p))). Pairs that haven't coalesced by T
  coalesce at T, when inverted lineages collapse to the origin.
- ST–INV: E = T + N_c. Distribution is T + Exp(mean N_c).
- ST–ST: E = N_c(1−p)(1 − e^(−T/(N_c(1−p)))) + N_c·e^(−T/(N_c(1−p))).

Compare full distributions, not just means.

Sanity check from the existing fly run (with flux, old units,
N_c = 3,050,122, p = 0.11, T = 1.3M), taken at the breakpoints:

| Pair | Simulated | Expected |
|---|---|---|
| INV–INV | 366k | 335k |
| ST–INV | 4.37M | 4.35M |
| ST–ST | 3.02M | 2.92M |

### 2. Equilibrium with flux

First confirm in code what `InversionAge: 0` means; it should mean no origin.
Then model a single site as a 3-state chain {SS, SI, II}:

- coalescence at rate 1/(N_c(1−p)) in SS and 1/(N_c·p) in II
- each lineage switches ST→INV at φp and INV→ST at φ(1−p)

Solve the linear system for E[T] over a grid of φ and p. Then use φ(x) from
task 0 to predict the spatial profile (breakpoints vs center) and compare it
with simulated windows.

### 3. msprime agreement with no inversion (p = 0)

Cases:

- one population, constant size
- one population with growth (after brief 01's discretization)
- two populations with a split and migration, **unequal sizes**

The third case directly tests the migration-semantics question in brief 01.
Use tskit branch-mode diversity and divergence. msprime is not installed; ask
before installing.

### 4. Two populations with an inversion

Use Guerrero et al. 2012's local-adaptation setup (equal sizes, different
frequencies between populations). Compare with their expectations, or with a
numerical solution of the structured chain.

### 5. Figure 2

Two panel sets: single population and two populations. Vary p, m, and φ. Show
the simulated mean with a CI against the expectation.

## Practical

- Use modest replicate counts and summarize per batch; do not keep the trees.
- Run on Slurm. Ask before smoke tests.
- Put new scripts in `tools/` and outputs in a new `validation/<name>_<date>/`.
  Coordinate with session 01 if it is still editing the repo.

## Done when

- Scripts, CSVs, and a draft Figure 2 exist.
- There is a one-page summary of what agrees and what doesn't.
- Every disagreement has been investigated as a possible bug before it is
  interpreted. Report any disagreement with Guerrero 2012 to the user right
  away.
