# Brief 04: Mosquito 2La empirical statistics

Read `00_shared_context.md` first. Also read
`/share/guerrerolab/baturne5/mosqLaics/handoff.txt`.

## Goal

Rafael's priority. Compute arrangement-specific diversity and divergence for
2La in Cameroon savanna and Uganda (Ag1000G Phase 1), so LAICS can be compared
with the published demography.

Write scripts in `/share/guerrerolab/baturne5/mosqLaics/`, **not** the LAICS
repo, so you don't collide with session 01. The mosquito handoff suggests
`tools/ag1k_phase1_2la_empirical_stats.py`; put it here instead.

## Status changes since the mosquito handoff

- The download is done. On 2026-12-09, all four md5 checks passed (log:
  `slurm-2502997.out`). Files are in `/share/guerrerolab/baturne5/ag1000g_phase1_ar3/`:
  - `ag1000g.phase1.ar3.haplotypes.2L.h5`
  - `samples.meta.txt`
  - `samples.karyotype.txt` (columns `ox_code`, `kt_2la`, `kt_2rb`; `kt_2la`
    is the number of 2La copies: 0 = 2L+a/2L+a, 2 = 2La/2La)
  - `AgamP3.accessible.fa`
- **Polarity.** 2L+a is derived and 2La is ancestral (Sharakhov et al. 2006,
  https://doi.org/10.1073/pnas.0509683103; outgroup support in Kamali et al.
  2012, https://doi.org/10.1371/journal.ppat.1002960).
  - LAICS's "inverted" arrangement (the one that collapses at the origin)
    should be **2L+a**.
  - Its frequency is 1 − f(2La): Cameroon savanna 0.423077, Uganda 0.378641,
    pooled 155/388 = 0.3995 (root proxy about 0.40).
  - Label empirical outputs explicitly as "2La (ancestral)" and
    "2L+a (derived)". Do not use bare ST/INV.
- 2La is shared across species (White et al. 2009,
  https://doi.org/10.1534/genetics.109.105817), so the relevant age is the age
  of 2L+a. The current `InversionAge: 2353800` has no documented source.
- The Dec 7 LAICS mosquito runs (`laics_output/real/parameters_mosq_20261207_*`)
  are invalid for three reasons: constant sizes from `start_size`, halved
  sizes, and reversed polarity. Do not use them.

## Tasks

1. Inspect the HDF5 schema without modifying the file. Merge metadata and
   karyotypes on `ox_code`.
2. Select samples:
   - Cameroon savanna: population CMS, region Gado-Badzere or Zembe-Borongo
   - Uganda: population UGS
   - Reproduce the handoff's counts: CMS 19/39/33, UGS 15/48/40.
3. Verify the 2La coordinates on AgamP3 (handoff: about
   2L:20,524,058–42,165,532) against Ag1000G or the literature. Record the
   coordinate convention.
4. **Homokaryotypes first.** Code 0 gives two 2L+a chromosomes; code 2 gives
   two 2La chromosomes.
   - For each deme, compute π for each arrangement and dXY between
     arrangements.
   - Do this for the whole inversion and in windows, with the accessibility
     mask in the denominators. Use an aggregate pairwise-complete estimator to
     match the fly pipeline.
   - Use scikit-allel. It is not in the main env; find or build one and ask
     before installing.
5. **Then add heterokaryotypes.** Score both phased haplotypes at the 2La tag
   SNPs, require one of each arrangement, check for phase switches, and record
   pass/fail with reasons. Recompute the statistics and compare them with
   the homokaryotype-only values.
6. Save:
   - cohort and sample table
   - chromosome counts per arrangement
   - whole-inversion summary CSV
   - windowed CSV
   - provenance: coordinates, mask, estimator, counts
   - a windowed π/dXY figure
7. Propose (do not apply) updated `SMC_input/parameters_mosq.yaml` values:
   2L+a frequencies, and sample counts that match the empirical chromosome
   counts. Also list sources found for the age of 2L+a.
   - `InversionRange` is currently `0 21640000`. The empirical interval is
     2L:20,524,058–42,165,532 (AgamP3, 1-based, inclusive), which is
     21,641,475 bp and includes both breakpoint regions (Sharakhov et al.
     2006: proximal 20,524,058–20,528,089, distal 42,165,182–42,165,532).
     Propose `0 21641475` so simulated and empirical intervals match.

## Do not

- Run LAICS for mosquito until brief 01's size and growth fixes land.
- Balance groups just to compute π/dXY.
- Apply strict relatedness or phase filtering except as sensitivity analyses.
  The user is wary of excessive filtering.
- Spend time on `abc_mosq_gene_flux.yaml`. ABC is secondary and the file
  still holds fly values.

Preferences: Slurm for compute, the `xfer` partition for any download, no
Colab, and keep sampling units explicit (individuals vs phased chromosomes).
