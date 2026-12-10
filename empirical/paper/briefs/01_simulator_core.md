# Brief 01: Simulator core (Demes semantics in param.py)

Read `00_shared_context.md` first.

## Goal

Make LAICS read a Demes file the way the Demes standard defines it, so the
paper's "Demes-compatible input" claim is true and runs can be checked against
msprime. There are three parts, in this order: size units, exponential growth,
and migration semantics (decision only). Each part is its own reviewable
diff. Do not commit without approval.

You are the only session that edits the LAICS repo while this brief is active.

## Where things are

- `src/param.py`
  - `epoch_start_size` (L144): returns `int(epoch.start_size)`.
  - `ancestor_size_at` (L204–212): returns `start_size` of the matching epoch.
  - `build_speciation_from_demes` (~L408–418): present-day sizes come from
    `epochs[-1].start_size`. For a growth epoch that is the size at the
    epoch's oldest end, not today's size.
  - `build_demography_from_demes_full` (~L488–530): size-change records are
    emitted only at epoch `end_time`, using `start_size`.
  - `write_migration_matrices_from_demes` (~L244–400): the context-adjusted
    matrices use `Deme.size_at(t)`, which already handles growth, but only at
    matrix change times.
- Both SMC and ARG consume param.py's output. Both treat size as a chromosome
  count: `simulate_smc.cpp` `computeTotalC_SMC` and `poisevents.cpp:105`.
  Fixing param.py therefore fixes both modes.
- C++ epochs are built in `src/world.cpp` (~L107–161). Check for any limit on
  the number of epochs before adding many.

## Tasks

### 1. Size units

- Convert Demes sizes (diploid individuals) to chromosome copies (×2) in one
  place, where param.py reads sizes from the graph.
- After the fix, check every Demes file:
  - `SMC_input/demes_dros.yaml`: 3,050,122 was doubled by hand. It must go back
    to 1,525,061, or the fly sizes get doubled twice.
  - `SMC_input/demes_mice.yaml` and `demes_mosq.yaml` already contain diploid
    values. Leave them.
  - `SMC_input/demes.yaml`, `demes_balancing_selection.yaml` (500) and
    `ARG_input/demes_arg.yaml` (1000) are toy configs. Ask the user what they
    intended.
  - `validation/arg_*_20261014` outputs were produced under the old
    convention. Note this in the handoff; do not regenerate them.
- Update tests under `tests/` that depend on sizes, and any printed labels so
  they say "diploid individuals".

### 2. Exponential (and linear) growth

- Right now, make param.py raise a clear error for any epoch with
  `size_function != "constant"`, so growth can no longer be dropped without
  notice. Ship this as its own small diff.
- Then add piecewise-constant discretization. Split each growth epoch into K
  steps. In each step, use the harmonic mean of N(t) over the step, so
  ∫dt/N(t) (the pair-coalescence hazard) is preserved exactly. Pick K from a
  tolerance, for example a maximum relative size change per step, and
  document it.
- Present-day sizes for leaf demes must be the size at time 0 (`end_size`),
  not `start_size`.
- The context-adjusted migration matrices depend on sizes. Recompute them at
  every new step time.
- Validate the discretization outside LAICS. Compare the original and
  discretized graphs with msprime, using the mean pairwise coalescence time per
  deme pair. msprime is not installed; ask before installing. Test cases:
  `demes_mosq.yaml`, and the Kapopoulou fly model once brief 05 provides it.

### 3. Migration semantics (decision, do not implement yet)

- Current behavior: the adjusted backward rate for a lineage in context
  (i, arrangement) is `m_ij * (N_j q_j)/(N_i q_i)`. The comment in
  `poisevents.cpp` ("RG Dec10: backward rate = m*q1/q2 where qi is the size of
  the context i") documents this. It is correct if `m` is a **forward**
  per-individual emigration rate, which is how Guerrero et al. 2012 set it up.
- Demes and msprime define `m_ij` as a **backward** rate: the fraction of
  deme i whose parents are in deme j. Under that definition, a lineage carrying
  a given arrangement moves from i to j at `m_ij * q_j / q_i` (frequency ratio
  only).
- The two differ by N_j/N_i:
  - equal-size models (Guerrero 2012): no difference
  - deer mice: about 1.14×
  - mosquito at the split: about 14× (3.10M vs 219k)
- Write up the two options for the user, with this recommendation: honor
  Demes backward semantics, because the paper claims Demes compatibility. The
  alternative is to document LAICS migration rates as forward rates. Rafael
  and Naren need to sign off. Brief 02 will test this against msprime.

### 4. Small fixes (optional, separate diffs)

- Warn or error when a deme named in the parameter YAML `Demes:` block is not
  in the graph. The fly run's `root: 0.47` was silently ignored.
- Known deferred edge case: overlapping demographic or speciation events at
  exactly the same time. Do not assume it is handled.

## Done when

- Each change exists as a separate diff the user has reviewed. Tests pass.
- There is a short Methods-ready note (in the handoff) that states:
  - sizes are diploid individuals, per the Demes spec
  - how growth is discretized, and the tolerance
  - which migration semantics LAICS uses, and why

## Do not

- Launch production runs.
- Edit the empirical data directories.
- Change C++ unless param.py cannot do the job.
