# An. gambiae 2La: Ag1000G Phase 1, Cameroon savanna vs Uganda

Decisions and sources for the mosquito system. Details and history are in `handoff.txt`.

## Arrangements
- 2La is **ancestral**, 2L+a is **derived** (Sharakhov et al. 2006, PNAS, doi 10.1073/pnas.0509683103).
  The PEST/AgamP3 reference carries 2L+a, so REF/ALT ≠ ancestral/derived.
- LAICS's "inverted" arrangement (the one that collapses at the origin) is **2L+a**.
  Its frequency is 0.423077 in Cameroon savanna, 0.378641 in Uganda, and 0.40 at the root
  (present-day pooled proxy, 155/388).
- Label outputs "2La (ancestral)" and "2L+a (derived)", never bare ST/INV.

## Samples and interval
- Cameroon savanna: population CMS, regions Gado-Badzere and Zembe-Borongo (91 mosquitoes,
  kt_2la 0/1/2 = 19/39/33). Uganda: population UGS (103 mosquitoes, 15/48/40).
- Inversion: 2L:20,524,058–42,165,532 (AgamP3, 1-based, inclusive, 21,641,475 bp). This
  includes both breakpoint regions (Sharakhov 2006: 20,524,058–20,528,089 and 42,165,182–42,165,532),
  which are entirely inaccessible.
- Empirical statistics so far use homokaryotypes only. Heterokaryotypes (task 5) come last.

## Demography (verified 2026-12-11)
- Source: Ag1000G Phase 1 (Nature 552:96, doi 10.1038/nature24995), Supplementary Table 2
  (MOESM4). Row `CMS_savanna_vs_UGS`, `sym_mig`, rep 3: best AIC of 20 runs (173879.08).
  Model shape is in supplement §8.2.2: exponential ancestral change until the split, then
  exponential change in each daughter population, with symmetric migration.
- **TS and TG in the table are years**, assuming 11 generations/year and μ = 3.5e-9 (§8.2.2;
  the kern-lab script scales times as 2·Nref/gensPerYear·T). In generations, TS = 349,611 and
  TG = 1,096,249. The old `simulator/SMC_input/demes_mosq.yaml` used the year values as
  generations, making every event 11× too recent.
- Sizes are diploid Ne. m = 2NIm / (2·NI) = 6.148e-6 per gamete per generation.
- Ancestral size at the split: we use the **published NF = 31.7M** (decision 2026-12-11). The
  fitting code integrates ancestral growth only over Tg, so the fitted spectrum actually used
  about 7.65M.
- Files:
  - `simulator/SMC_input/demes_mosq_phase1_corrected.yaml`: the published model (diploid,
    exponential, times in generations).
  - `simulator/SMC_input/demes_mosq_phase1_laics.yaml`: LAICS input, generated with
    `simulator/tools/discretize_demes_for_laics.py`. Sizes ×2 (chromosome copies), and each
    exponential epoch is split into constant steps (max size ratio 1.1 per step,
    coalescence-rate preserving). This is a stopgap, needed because param.py reads only
    `start_size`, until brief 01 fixes param.py. If param.py starts doubling sizes, regenerate
    with `--copies-per-individual 1`.

## LAICS settings
- `BasesPerMorgan` stays at 1e8 (1 cM/Mb). In SMC mode it has no effect: crossing-over is
  hardcoded at r = 1e-8 per bp per generation (`simulator/src/smc.cpp`, `const double r = 1.0e-8`).
  Recombination rate affects window-to-window variance and LD, not mean π or dXY.
- `InversionRange`: proposed `0 21641475` to match the empirical interval.
- `InversionAge`: provisional `2353800` generations, "from He 2015" (user, 2026-12-11). Check the
  units against the source: 2,353,800 / 11 ≈ 213,982, so this may be an age in years converted
  at 11 generations/year.
- Mutation rate for comparing simulated trees with data: 3.5e-9 (the Phase 1 value).
