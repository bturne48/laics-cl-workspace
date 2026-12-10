# Brief 05: Fly In(3R)P demography and inversion parameters

Read `00_shared_context.md` first. Also read
`/share/guerrerolab/baturne5/dgrp_pubdata/dgn3r_payne/handoff.txt`.

## Goal

Replace the constant-size Zambia control with the published Kapopoulou et al.
history and documented inversion parameters. Then test whether LAICS recovers
the empirical In(3R)P pattern.

## What the data show

Zambia, 20 ST + 20 INV chromosomes, unmasked. Whole-inversion values:

- π_ST 0.00983
- π_INV 0.00795
- dXY 0.01035

INV π by tenth of the inversion (100-kb windows):

| Tenth | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 |
|---|---|---|---|---|---|---|---|---|---|---|
| INV π | .0055 | .0081 | .0095 | .0093 | .0077 | .0083 | .0089 | .0085 | .0075 | .0058 |

That is the expected center-high, breakpoint-low shape.

The constant-size control (N_c 3,050,122, p 0.11, age 1.3M, μ 1.3e-9)
reproduces the shape: edge/center TMRCA ratio 0.43, vs about 0.67 in the
data. But simulated π_INV is about 4x too low (0.00205).

## Tasks

1. **Write a Demes file for the published model.** Source: Kapopoulou,
   Pfeifer, Jensen & Laurent 2018, *GBE* 10:2338
   (https://doi.org/10.1093/gbe/evy185). The paper's keywords include
   inversion polymorphisms, so check how inversions were handled in their
   data.
   - From the main text and supplement, record the dimensionless parameters,
     the μ = 1.3e-9 conversion, the growth functions, and the migration
     directions.
   - Write a new versioned file, `SMC_input/demes_dmel_kapopoulou2018.yaml`,
     with **diploid** sizes and comments citing tables and figures. Do not
     edit `demes_dros.yaml`; session 01 owns that file.
   - Validate it with `demes`, and with msprime once available (ask before
     installing). Compare against values the paper reports.
2. **Decide Zambia-only vs two populations.** West Africa ST windows fail
   masking. If Zambia-only, check whether omitting the West Africa deme
   changes Zambia lineages, e.g. through migration into Zambia.
3. **Find sources for the inversion parameters:**
   - In(3R)P age (1.3M generations)
   - Zambia frequency (0.11)
   - the ancestral frequency 0.47. It was ignored because the Demes file has
     no root deme.
   Report sources, or say there is none. Recommend whether a frequency
   history (an ancestral deme with a different frequency) is justified.
4. **Fix `SMC_input/parameters_dros.yaml`.** Coordinate with session 01, or
   propose a diff:
   - `InversionRange: "0 8311802"` (currently 1,802 bp short)
   - comment "2La" → In(3R)P
   - make the root frequency map to a real deme
5. **After brief 01 lands, run a pilot.**
   - Compute summaries per batch, using `tools/mean_tmrca_windows.py` and
     `tools/compare_dros_empirical_pi.py` with `--mutation-rate 1.3e-9`. Do
     not keep the trees.
   - The current `SMC_input/slurm_adv.yaml` (4 GB, 2 h) is too small. The last
     run needed about 2h45m and 3.1 GB per 312 replicates.
6. Report the fit for both the edge/center shape and the overall level.

## Do not

- Fit Ne to the observed π and call it the published model.
- Use μ = 5.49e-9 with Kapopoulou's absolute sizes.
- Delete or duplicate the 2.6 TB run.
- Infer natural frequency from the balanced 20/20 sample.
