# LAICS paper workstreams: shared context

Read this before your workstream brief (01–06). Written 2026-12-09.

## Project

LAICS simulates the genealogy of sequence inside a polymorphic chromosomal
inversion using a sequential Markov coalescent (SMC). It writes one tskit
`.trees` file per replicate. It extends Peischl et al. 2013, *Heredity*
(https://doi.org/10.1038/hdy.2013.38) and builds on the inversion structured
coalescent of Guerrero, Rousset & Kirkpatrick 2012, *Phil Trans B*
(https://doi.org/10.1098/rstb.2011.0246).

- Repo: `/usr/local/usrapps/guerrerolab/baturne5/self_installed_programs/latestLaics-smc-integration`
- Branch `smc-integration`, HEAD `c87f08c`. Co-developer: Naren.
- Launcher: `python src/param.py --mode smc --config SMC_input/parameters_X.yaml --demes SMC_input/demes_X.yaml`
  (Slurm array mode is set in the parameter YAML; see `handoff.txt`).
- Paper draft: `paper.tex` and outline `paper.txt` in the repo root.

## Paper decisions (from the user)

- Target journal: *Bioinformatics*.
- Framing: LAICS is a **simulator** of inversions with age, gene flux,
  arrangement frequency, and demography. Inference such as ABC is a possible
  downstream use, not the selling point. Do not describe LAICS as estimating
  parameters.
- Empirical goal: show a known pattern in a well-known inversion, then show
  that LAICS recovers that pattern under most or all of the published
  demography.
- Three systems: *D. melanogaster* In(3R)P, deer mouse inv3.0, and
  *An. gambiae* 2La. The advisor (Rafael Guerrero) specifically wants the
  mosquito case.
- `DriftSimulation` is not used. Arrangement frequencies are fixed within
  epochs.
- Results that disagree with Guerrero's earlier inversion-coalescent work
  would be a concern. Treat any disagreement as a possible bug first.

## Model semantics as currently coded (SMC)

- A pair of lineages in the same context (population, arrangement) coalesces
  at rate `1/(popSize * freq)` (`computeTotalC_SMC`, `src/simulate_smc.cpp`
  ~L85–103). `popSize` is whatever param.py passes, which is currently the Demes
  `start_size` unchanged. LAICS therefore treats it as **chromosome copies**.
- Between-arrangement flux at position x has two parts. Heterokaryotypic gene
  conversion (GC) has a uniform rate. Double recombination (DR) has a
  triangular profile that peaks at the inversion midpoint
  (`triangleHeightAtX_SMC`). Both are scaled by the frequency of the
  *opposite* arrangement (`computeTotalG_SMC`). Homokaryotypic GC is scaled by
  the same-arrangement frequency.
- Tract lengths: a GC tract runs from the start point x to x + `TractSize`. A
  DR tract ends at a point drawn uniformly from [max(x, midpoint), R]. The
  simulated fly profile is symmetric about the midpoint.
- Inversion age T: at T, all inverted lineages collapse into one origin
  lineage and flux stops (`collapseInversionAge_SMC`).
- Migration: param.py writes context-adjusted backward rates
  `m_ij * (N_j q_j) / (N_i q_i)` (~L379–396), and the SMC reads these
  (`src/smc.cpp` ~L739–750). See brief 01 for why this matters.

## Cross-cutting findings from 2026-12-09

1. **Population-size units.** Demes and msprime define sizes as diploid
   individuals. LAICS uses them as chromosome copies. The fly control
   confirms it: an input of 3,050,122 gives a standard-arrangement TMRCA of
   ~3.05M generations. The fly Demes file was doubled by hand. The mouse and
   mosquito files were not, even though their sources are diploid. Howell et
   al. used Moments with N = θ/(4μL); the mosquito dadi migration conversion
   also assumes diploid sizes. The mouse and mosquito runs so far therefore
   used half-size populations.
2. **Exponential growth is silently ignored.** param.py reads only
   `start_size`. The Dec 7 mosquito runs held Uganda at 219,272, its size at
   the split, instead of letting it grow to 6.1M.
3. **Migration semantics.** The adjustment above treats a Demes rate as a
   forward emigration rate. Demes rates are backward. The two agree only when
   population sizes are equal (brief 01).
4. **2La polarity.** 2L+a is the derived arrangement and 2La the ancestral one
   (Sharakhov et al. 2006, https://doi.org/10.1073/pnas.0509683103). LAICS's
   "inverted" arrangement is the one that collapses at the origin, so it
   should be 2L+a.
5. **Deer mouse inv3.0 is spatially asymmetric.** The right ~30% of the
   published interval is barely differentiated. Saturna's ST/ST sample is
   2 mice whose chromosomes are nearly identical over long stretches (brief 03).
6. **Fly In(3R)P.** Inverted-arrangement π shows the expected center-high,
   breakpoint-low shape, and LAICS reproduces that shape. The level is ~4x too
   low in a constant-size control (brief 05).
7. **Flux-free limit checks pass at the fly breakpoints.** INV-INV TMRCA is
   366k vs N·p = 335k expected. ST-INV is 4.37M vs T + N = 4.35M (brief 02).

## Decisions pending (user, Rafael, Naren)

- Changing the size convention in param.py. This affects every config.
- Migration semantics: honor Demes backward rates, or keep forward rates.
- Deer mouse demography: two-island model (Howell et al. Fig. S25, current) or
  the three-population best-fit model (Fig. 8).
- Naming for 2La vs 2L+a in the paper.

Do not implement any of these without the user's sign-off.

## Working rules

- The LAICS worktree is very dirty and contains the user's uncommitted work.
  Never reset, clean, stash, stage, or commit without explicit approval.
- Only one session edits the LAICS repo at a time. Sessions 03–05 should write
  new scripts in their own data directories.
- Code style: short, procedural, readable. Limited abstraction, no frameworks,
  no verbose comments. Preserve Naren's naming and organization. Make one
  conceptual change per diff so the user can review it.
- Ask before running smoke tests. Use Slurm for compute and the `xfer`
  partition for downloads. Prefer scikit-allel for population-genetic
  statistics.
- Compute compact summaries during or right after each batch. Do not keep
  another multi-terabyte tree collection. Never delete or duplicate the 2.6 TB
  fly run (`/share/guerrerolab/baturne5/laics_output/real/parameters_dros_20261130_123603_747732`).
- Explain results in biological terms.

## Environment

- `source "$(conda info --base)/etc/profile.d/conda.sh"; conda activate /usr/local/usrapps/guerrerolab/baturne5`
- `/usr/local/usrapps/guerrerolab/baturne5/bin/python` has tskit 1.0.3, numpy,
  demes 0.2.3, and PyYAML. It does **not** have msprime, scipy, scikit-allel,
  pandas, or matplotlib.
- `/share/guerrerolab/baturne5/envs/ag3-dadi/bin/python3.11` was used for
  deer-mouse plotting. Check its contents before relying on it.
- SLiM is not installed. Ask before installing anything.

## Existing handoffs

- LAICS and deer-mouse simulations: `handoff.txt` (repo root)
- Fly: `/share/guerrerolab/baturne5/dgrp_pubdata/dgn3r_payne/handoff.txt`
- Mosquito: `/share/guerrerolab/baturne5/mosqLaics/handoff.txt`
- Deer-mouse empirical: `/share/guerrerolab/baturne5/deer_mouse_gulf_islands/handoff.txt`

Before ending a session, update your workstream's handoff, or this briefs
folder, with what you did, what you found, and what is still open.
