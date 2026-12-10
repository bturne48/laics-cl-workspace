# Drosophila In(3R)P LAICS project handoff

Status date: 9 December 2026

The empirical Drosophila Genome Nexus pipeline is complete for the 61 selected
chromosome-3R genomes, including nucleotide diversity, differentiation,
Tajima's D, LD, one-megabase flanks, and whole-arm background diversity. A
10,000-replicate Zambia-only LAICS control also completed successfully and was
summarized from its tree sequences. That simulation is useful diagnostically,
but it is not a faithful implementation of the published Kapopoulou et al.
Zambia--West Africa demographic model. At the paper-consistent mutation rate,
the control approximately reproduces standard-arrangement diversity and
ST--INV divergence but severely underpredicts inverted-arrangement diversity.
The next scientific task is therefore to resolve the demographic translation
and then test effective between-arrangement gene flux conditional on an
externally fixed inversion age.

## Working locations and preservation warnings

### LAICS SMC integration repository

```text
/usr/local/usrapps/guerrerolab/baturne5/self_installed_programs/latestLaics-smc-integration
```

- Branch: `smc-integration`
- HEAD: `c87f08ced7451ebfcc4719b87aaaa3e30a95c6f6c`
  (`allow for lower migration rates`)
- Current executable SHA-256:
  `4bb6adab53fec1084ba44c494471b3b4806d455f6a492934e1af06f3d2f56036`
- The worktree is very dirty. It includes a modified compiled executable and
  Slurm configuration, deleted older examples, and many untracked scripts,
  tests, configs, logs, validation outputs, and unrelated mosquito/deer-mouse
  work. Do not reset, clean, delete, stage, or commit broadly.
- Relevant Drosophila files described below are also untracked. Preserve them.

### Empirical DGN pipeline repository

```text
/usr/local/usrapps/guerrerolab/baturne5/self_installed_programs/latestLaics
```

- Branch: `smc-diagnostics`
- HEAD: `92305c85ffc3f8dce4ee9f35f0baae32f850f5de`
- The empirical pipeline under `config/`, `docs/`, `jobs/`, `scripts/`, and
  `tests/` is untracked; `laics.slurm` has a pre-existing modification.
- Do not assume that the two repositories have identical parser behavior. The
  integration branch is newer and preserves low migration rates at ten-decimal
  precision; the older empirical audit correctly describes its inspected
  revision but is outdated on that one specific point.

### Data and simulation roots

```text
/share/guerrerolab/baturne5/dgrp_pubdata/dgn3r_payne
/share/guerrerolab/baturne5/laics_output/real/parameters_dros_20261130_123603_747732
```

The completed LAICS run occupies approximately 2.6 TB. Do not duplicate or
merge the tree files. Do not delete them without explicit user approval. Future
parameter screens should calculate compact summaries during or immediately
after each batch rather than retain another multi-terabyte tree collection.

## Biological design and coordinate contract

- Species: *Drosophila melanogaster*.
- Target: *In(3R)P* on dm3 chromosome arm 3R.
- Published interval: 3R:12,257,931--20,569,732, interpreted as 1-based
  inclusive.
- Equivalent sequence slice: `[12,257,930, 20,569,732)` in 0-based half-open
  coordinates.
- Exact length: 8,311,802 bp.
- Correct LAICS relative interval: `InversionRange: "0 8311802"`; the right
  endpoint is exclusive.
- Primary manifest design: Zambia `pop0`, 20 ST + 20 INV; pooled West Africa
  `pop1`, 11 ST + 10 INV. Total: 61 genomes.
- The balanced 20/20 Zambia sample is an ascertainment design and does not imply
  an inversion population frequency of 0.5.
- The selected set uses the first eligible manifest rows rather than a random
  sample. A seeded subset sensitivity analysis remains optional future work.
- Raw SRA reads were not needed. The pipeline used prealigned DGN Release-5
  consensus sequences and retained `N` as missing data.

## Completed empirical pipeline

Primary code and documentation are in the empirical pipeline repository:

```text
config/analysis.yaml
config/analysis_1mb_flanks.yaml
docs/dgn_payne_pipeline.md
docs/laics_demes_audit.md
jobs/download_dgn_archives.slurm
jobs/dgn_payne_empirical.slurm
scripts/01_validate_manifest.py
scripts/02_extract_dgn_3R.py
scripts/03_mask_and_qc.py
scripts/04_empirical_window_stats.py
scripts/05_plot_empirical_pi.py
scripts/06_whole_arm_pi.py
scripts/07_empirical_secondary_stats.py
scripts/08_plot_secondary_stats.py
scripts/dgn_pi.py
scripts/dgn_pipeline_common.py
scripts/dgn_secondary_stats.py
tools/audit_demes_parser.py
```

Verified input identities:

- Manifest XLSX SHA-256:
  `bb867cd325afb800c1d5d3503a188b0e98baa45f9a1dfc1512c600c64b3c33a7`
- DPGP2 archive MD5: `d1effb9920a96d936a816b37f92aaeac`
- DPGP3 archive MD5: `906d282740a56e5273a4cbc5abfb61f9`
- Mask package SHA-256:
  `a391ec8a5a8d13fd73061d6861baf8ea415170fd85632f6690f58dea32dc0955`

All 61 selected files mapped uniquely. Every full 3R consensus is 27,905,053
bases and contains only `A/C/G/T/N`. DPGP2 and DPGP3 supplied 21 and 40 unique
3R members, respectively. The DPGP3 archive is gzip despite its historical
`.tar.bz2` filename; extraction detects compression from file magic.

The primary pi estimator is aggregate pairwise complete:

```text
sum of pairwise nucleotide differences / sum of callable pair-site comparisons
```

`N` contributes to neither numerator nor denominator. Rows below 50% of the
maximum callable pair-site comparisons are flagged; raw estimates remain in
`pi_unfiltered`.

### Main empirical outputs

```text
/share/guerrerolab/baturne5/dgrp_pubdata/dgn3r_payne/results/empirical_100kb.tsv
/share/guerrerolab/baturne5/dgrp_pubdata/dgn3r_payne/results/whole_3R_pi.tsv
/share/guerrerolab/baturne5/dgrp_pubdata/dgn3r_payne/results/sample_file_map.tsv
/share/guerrerolab/baturne5/dgrp_pubdata/dgn3r_payne/results/sequence_qc.tsv
/share/guerrerolab/baturne5/dgrp_pubdata/dgn3r_payne/results/sample_window_callability.tsv
/share/guerrerolab/baturne5/dgrp_pubdata/dgn3r_payne/results/mask_intervals_applied.tsv
/share/guerrerolab/baturne5/dgrp_pubdata/dgn3r_payne/results/masking_provenance.tsv
/share/guerrerolab/baturne5/dgrp_pubdata/dgn3r_payne/results_1mb_flanks/empirical_100kb.tsv
/share/guerrerolab/baturne5/dgrp_pubdata/dgn3r_payne/results_1mb_flanks/empirical_dxy_fst_100kb.tsv
/share/guerrerolab/baturne5/dgrp_pubdata/dgn3r_payne/results_1mb_flanks/empirical_tajima_ld_100kb.tsv
```

Key unmasked Zambia whole-inversion statistics:

| Statistic | ST | INV | Between arrangements |
|---|---:|---:|---:|
| Aggregate pi | 0.0098278337 | 0.0079483435 | -- |
| Aggregate dXY | -- | -- | 0.0103462301 |
| Aggregate Hudson FST | -- | -- | 0.140935 |
| Mean windowed Tajima's D | -0.7528 | -0.0774 | -- |
| Mean windowed LD, r2 | 0.0656 | 0.1187 | -- |

The LD statistic uses complete biallelic SNPs, MAF at least 0.1, and SNP-pair
distances of 1--10 kb within each 100-kb window. Tajima's D uses sites called
in all 20 chromosomes of the arrangement. The exact whole-inversion dXY above
was recalculated directly from the 20 ST and 20 INV core consensus sequences,
not approximated from flank windows.

Whole-3R Zambia pi is 0.007599 ST, 0.006883 INV, and 0.007550 pooled before
additional DGN masking. The final requested empirical figure uses a single
pooled whole-3R horizontal background line.

Primary figures:

```text
/share/guerrerolab/baturne5/dgrp_pubdata/dgn3r_payne/figures/empirical_pi_100kb_1mb_flanks_zambia_whole3r.png
/share/guerrerolab/baturne5/dgrp_pubdata/dgn3r_payne/figures/empirical_pi_100kb_1mb_flanks_zambia_whole3r.pdf
/share/guerrerolab/baturne5/dgrp_pubdata/dgn3r_payne/figures/empirical_dxy_fst_100kb_1mb_flanks_zambia.png
/share/guerrerolab/baturne5/dgrp_pubdata/dgn3r_payne/figures/empirical_dxy_fst_100kb_1mb_flanks_zambia.pdf
/share/guerrerolab/baturne5/dgrp_pubdata/dgn3r_payne/figures/empirical_tajima_d_ld_100kb_1mb_flanks_zambia.png
/share/guerrerolab/baturne5/dgrp_pubdata/dgn3r_payne/figures/empirical_tajima_d_ld_100kb_1mb_flanks_zambia.pdf
```

The final Zambia pi plot has the requested title and legend typography, uses
`Position (Mb)` on the x-axis, omits the bottom estimator footnote, and labels
the pooled line with the pi symbol and the 3R background description.

### Masking conclusions

- All unmasked primary windows pass the 0.5 callable-pair threshold.
- All masked primary Zambia group windows still pass.
- All 84 masked WA-ST windows fail because several genomes are wholly or
  nearly wholly masked over Payne. GA130, GA145, and GU3-3 are fully masked;
  NG9 retains about 3.2% callable sequence. ZI397N is fully IBD-masked, but the
  Zambia group remains sufficiently callable.
- The masked WA-ST raw values remain auditable but are not valid primary
  threshold-passing estimates. This is why the current validation focus is
  Zambia-only.

### Empirical test status

On 9 December 2026, 30 focused tests passed:

- 13 manifest/archive/extraction/masking tests.
- 17 pi, dXY/FST, Tajima's D, LD, whole-arm, and parser-audit tests.

## LAICS parser and demographic findings

1. The parser does not implement Demes exponential size functions. It reads
   `start_size`, ignores `end_size`/`size_function`, and emits step changes only
   at positive epoch boundaries. A piecewise-constant approximation is possible
   but must be deliberate and validated against the published trajectory.
2. The integration branch now preserves migration rates near `1e-6` by rounding
   serialized matrices at ten decimal places; the targeted precision test
   passes. Older audit text describing five-decimal erasure applies to the
   older inspected revision.
3. Migration still receives an arrangement-context size adjustment. Its
   relationship to Demes backward migration semantics requires a derivation and
   targeted validation before claiming a faithful two-population model.
4. LAICS population sizes act as chromosome-copy context sizes. The completed
   run used 3,050,122 gene copies, twice the published ancestral diploid
   `Ne=1,525,061`. Its standard-arrangement mean TMRCA near 3.05 million
   generations is consistent with that working convention, but a formal
   coalescence-time regression test is still desirable.
5. Arrangement labels are not self-describing in tree-sequence node metadata.
   Downstream tools rely on deterministic sample ordering and assert the
   configured sample-ID slices.
6. The exact provisional `demes_dmel_kapopoulou2018.yaml` named in the original
   handoff was not present. The full published endpoints, growth trajectories,
   migration directions, and dimensionless dadi scaling still need a single
   versioned source of truth.

The published Kapopoulou parameters were converted assuming mutation rate
`1.3e-9` per site per generation. Using another mutation rate with those same
absolute sizes and times is inconsistent. A different mutation rate requires a
consistent conversion from the original dimensionless dadi parameters, not an
ad hoc change to one population size.

## Completed Zambia-only LAICS control

Run directory:

```text
/share/guerrerolab/baturne5/laics_output/real/parameters_dros_20261130_123603_747732
```

Verified completion:

- Slurm job: `2165221`.
- 32 array tasks completed with exit code 0 when audited after completion.
- Exactly 10,000 expected `.trees` files are present.
- All 32 `simulation.log` files contain a 100% completion marker.
- No checked simulation log contains an error pattern.
- Task runtimes were approximately 2 h 39 min to 2 h 56 min.
- Peak memory was approximately 3.1 GB per task.
- Storage is approximately 2.6 TB.

Exact submitted Slurm resources were one CPU, 5 GB, and four hours per task.
The repository's current `SMC_input/slurm_adv.yaml` instead says 4 GB and two
hours, which is too short for a comparable run and must be adjusted before any
new full-length production submission.

Materialized model:

- One constant-size Zambia population; no split, migration, growth, or other
  demographic event.
- Population size: 3,050,122 chromosome copies.
- Inversion frequency: 0.11.
- Samples: 20 ST + 20 INV.
- Inversion age: 1,300,000 generations.
- Homokaryotypic gene conversion: `4.88e-8`.
- Heterokaryotypic gene conversion: `4.88e-7`.
- Double recombination: `4.88e-7`.
- Tract size: 200 bp.
- Recombination scale: 1 cM/Mb (`BasesPerMorgan: 1e8`).
- Simulated length: 8,310,000 bp.

Important limitations:

- This is a constant-ancestral-size control, not the published Kapopoulou
  history.
- The range is 1,802 bp shorter than the correct 8,311,802-bp interval.
- The current parameter comment incorrectly calls the region `2La`; it is
  *In(3R)P*.
- `root` inversion frequency 0.47 appears in the parameter YAML, but the Demes
  file has no root deme. The run details report only `pop0` frequency 0.11, so
  the 0.47 value did not create an ancestral-frequency phase.
- The simulation contains no one-megabase flanks. Empirical/simulated
  comparisons therefore cover the inversion core only.

### TMRCA summary

Compact output:

```text
/share/guerrerolab/baturne5/laics_output/real/parameters_dros_20261130_123603_747732/mean_pairwise_tmrca_by_arrangement_10kb.csv
/share/guerrerolab/baturne5/laics_output/real/parameters_dros_20261130_123603_747732/mean_pairwise_tmrca_by_arrangement_10kb.svg
```

It contains 831 nonoverlapping 10-kb windows and all 10,000 replicates in every
window.

| Pair category | Mean TMRCA, generations | Spatial pattern |
|---|---:|---|
| ST--ST | 3,048,440 | Nearly flat around 3.05 million |
| INV--INV | 789,229 | About 0.37 million at edges; maximum about 1.13 million centrally |
| ST--INV | 4,129,563 | About 4.37 million at edges; minimum about 3.94 million centrally |

The analysis tool reports TMRCA. Expected pairwise diversity is therefore
`2 * mutation_rate * TMRCA`. Equivalently, tskit branch-mode diversity already
equals total pairwise branch length `2*TMRCA` and should be multiplied by the
mutation rate only.

### Correct mutation-rate comparison

Paper-consistent outputs generated on 9 December 2026:

```text
/share/guerrerolab/baturne5/laics_output/real/parameters_dros_20261130_123603_747732/pi_comparison_mu1p3e9/expected_pi_by_arrangement_10kb.csv
/share/guerrerolab/baturne5/laics_output/real/parameters_dros_20261130_123603_747732/pi_comparison_mu1p3e9/simulated_empirical_pi_100kb.csv
/share/guerrerolab/baturne5/laics_output/real/parameters_dros_20261130_123603_747732/pi_comparison_mu1p3e9/simulated_empirical_pi_100kb.svg
```

| Statistic | Simulated | Empirical | Simulated/empirical |
|---|---:|---:|---:|
| ST pi | 0.00792594 | 0.00982783 | 0.806 |
| INV pi | 0.00205200 | 0.00794834 | 0.258 |
| ST--INV divergence / dXY | 0.01073686 | 0.01034623 | 1.038 |

The SVG is valid XML. The 10-kb and 100-kb CSVs have 831 and 84 data rows,
respectively.

Earlier outputs under `pi_comparison/` used provisional mutation rate
`5.49e-9` and must be treated only as a sensitivity calculation. They produced
ST pi 0.03347, INV pi 0.00867, and ST--INV divergence 0.04534. That apparent
standard-diversity excess was primarily a mutation-rate scaling inconsistency,
not evidence that the dadi-inferred ancestral size should be replaced by a
pi-fitted size.

### Scientific interpretation

With the correct mutation rate, background ST diversity and cross-arrangement
divergence are reasonably close for a crude constant-size control, but INV
diversity is much too low. The relative deficit does not depend on mutation
rate: simulated `INV/ST pi` is about 0.259 versus empirical 0.809.

Empirical INV pi corresponds to an approximate neutral mean pairwise TMRCA of
3.06 million generations at `mu=1.3e-9`, whereas the simulation gives about
0.789 million. Leading conditional explanations are:

- a single inversion origin at 1.3 million generations truncates inverted
  ancestry unless sufficient ancestry crosses between arrangements;
- frequency 0.11 leaves a small inverted chromosome context and accelerates
  coalescence;
- heterokaryotypic gene conversion and double recombination may be too weak,
  mis-scaled, or implemented differently from the intended biological rates;
- inversion age, present/historical frequency, or both may be inaccurate;
- the unused root-frequency setting means the simulated frequency history is
  simpler than intended.

These are hypotheses, not yet parameter estimates. Sample ordering and gene
flux event semantics should be audited before giving the discrepancy a purely
biological interpretation.

## Effective gene-flux ABC work

The original mouse-specific inversion-age rejection ABC was left intact:

```text
tools/abc_inversion_age.py
```

A Drosophila effective-flux adaptation was added:

```text
tools/abc_gene_flux.py
SMC_input/abc_dros_gene_flux.yaml
tests/test_abc_gene_flux.py
```

It is a downstream sensitivity/inference tool, not part of the LAICS simulator
core. It fixes:

- inversion age at 1,300,000 generations;
- homokaryotypic gene conversion at `4.88e-8`.

It estimates one common effective multiplier applied to:

- heterokaryotypic gene conversion, baseline `4.88e-7`;
- double recombination, baseline `4.88e-7`.

The ABC distance is RMS relative error using:

- Zambia whole-inversion INV pi: 0.007948343488697846;
- Zambia whole-inversion ST--INV dXY: 0.01034623007777857.

Zambia ST pi 0.009827833702549402 is held out as a demographic-fit check. The
configuration declares `mu=1.3e-9`; replicate summary CSVs do not embed that
metadata, so the summary command must explicitly use the same rate.

The tool validates that every scenario holds age and homokaryotypic conversion
fixed and that both between-arrangement rates share one multiplier. It writes a
posterior table and all accepted simulations. It corrects unequal replicate
counts by normalizing per-grid-point acceptance rates, corresponding to a
uniform prior over tested grid points. An equally spaced log grid therefore
approximates a log-uniform prior.

Test status on 7 December 2026:

- Four focused ABC tests passed.
- Thirty combined ABC, grid-expansion, and Slurm-materialization tests passed.

No Drosophila flux grid or ABC posterior has been run. The current generic
`GridSearch` changes multiple keys one at a time rather than jointly. A valid
effective-flux grid must materialize both rates with the same multiplier in
each scenario; the ABC correctly rejects a grid that changes only one.

## Prioritized future goals

### 1. Preserve and document the current state

- Do not clean either dirty repository.
- Version or selectively commit only after reviewing ownership of all unrelated
  changes.
- Preserve the compact summaries and the new `mu=1.3e-9` comparison.
- Decide with the user whether the 2.6-TB tree collection must be retained after
  all desired summaries are safely archived. Any deletion requires explicit
  approval.

### 2. Establish a faithful demographic source of truth

- Obtain and version the exact Kapopoulou model or reconstruct it from the
  paper's dimensionless dadi parameters, including endpoint sizes, times,
  asymmetric migration, and the original `mu=1.3e-9` scaling.
- Do not replace the published ancestral size with a value fitted to the
  empirical inversion pi.
- Either implement exponential size evaluation in LAICS or generate a
  piecewise-constant approximation. If discretizing, use enough epochs to
  preserve cumulative coalescence hazard and document an error tolerance.
- Validate the approximation outside LAICS before a full run.
- Decide whether the immediate goal is a Zambia-only conditional analysis or
  the full Zambia--West Africa model. The latter remains complicated by masked
  WA-ST callability.

### 3. Audit inversion and gene-flux parameters

- Verify the literature/provenance for inversion age 1.3 million generations,
  Zambia frequency 0.11, ancestral frequency 0.47, recombination scale, tract
  size, and all three gene-flux rates.
- Confirm the units and event semantics of heterokaryotypic gene conversion and
  double recombination in both Python configuration and C++ simulation code.
- Verify representative tree sample assignments and, ideally, store arrangement
  identity as tree-sequence metadata.
- Resolve whether the root-frequency value should be represented by an actual
  ancestral deme or another explicit frequency event.

### 4. Build a storage-safe coupled flux grid

- Hold inversion age fixed at 1.3 million generations for the first analysis.
- Use a broad, explicitly labeled sensitivity prior, for example common
  multipliers from 0.1 to 100 on a log-spaced grid; include zero separately as
  a diagnostic rather than part of a log prior.
- Add a coupled-grid materializer or generate explicit per-scenario YAML files
  so heterokaryotypic conversion and double recombination scale together.
- Begin with a small pilot, not 10,000 replicates per grid point. Approximately
  30--50 grid values and 50--100 replicates per value is a reasonable starting
  design, subject to runtime benchmarking.
- Calculate whole-inversion summaries immediately and avoid retaining all tree
  files. Use the full empirical sample counts for final posterior checks; a
  smaller sample can be used only for initial software screening.
- Increase the Slurm time limit beyond two hours or reduce work per task based
  on a pilot benchmark.

### 5. Run and validate the ABC

After valid scenario summaries exist:

```bash
python tools/abc_gene_flux.py /path/to/completed_flux_grid \
  --config SMC_input/abc_dros_gene_flux.yaml \
  --accept 0.05
```

- Interpret the result as an effective gene-flux multiplier conditional on
  fixed age, demography, frequency history, and LAICS event semantics.
- Do not describe it as separate biological estimates of gene-conversion and
  double-crossover rates.
- Examine sensitivity to acceptance fraction and prior grid spacing.
- Perform posterior predictive checks on held-out ST pi.
- Extend the distance to compact spatial summaries, especially edge/center INV
  pi and dXY, before treating the result as a robust inference. The current ABC
  uses whole-inversion means only.

### 6. Extend the empirical/simulation comparison

- Compare simulation replicate intervals rather than only mean trajectories.
- For pi and dXY, branch-mode tree statistics are appropriate with correct
  mutation scaling.
- For SNP-based FST and LD, overlay neutral mutations and apply the same sample,
  callability, MAF, and distance filters as the empirical pipeline. Branch-mode
  quantities are not a substitute for SNP-based LD.
- Add the exact 1,802 missing bases in future simulations and add one-megabase
  flanks only if a biological question requires them.
- Revisit the two-population Zambia--West Africa comparison only after the
  demographic model and WA masking limitations are explicitly resolved.

## Useful verification commands

Empirical tests:

```bash
cd /usr/local/usrapps/guerrerolab/baturne5/self_installed_programs/latestLaics
/usr/local/usrapps/guerrerolab/baturne5/bin/python -m unittest discover \
  -s tests -p 'test_dgn*.py' -v
/usr/local/usrapps/guerrerolab/baturne5/bin/python -m unittest \
  tests.test_empirical_pi tests.test_secondary_stats \
  tests.test_whole_arm_pi tests.test_demes_parser_audit -v
```

ABC and Slurm workflow tests:

```bash
cd /usr/local/usrapps/guerrerolab/baturne5/self_installed_programs/latestLaics-smc-integration
/usr/local/usrapps/guerrerolab/baturne5/bin/python -m unittest \
  tests.test_abc_gene_flux tests.test_run_smc_batch \
  tests.test_submit_smc_slurm -v
```

Recreate the paper-consistent pi comparison:

```bash
cd /usr/local/usrapps/guerrerolab/baturne5/self_installed_programs/latestLaics-smc-integration
/usr/local/usrapps/guerrerolab/baturne5/bin/python \
  tools/compare_dros_empirical_pi.py \
  /share/guerrerolab/baturne5/laics_output/real/parameters_dros_20261130_123603_747732/mean_pairwise_tmrca_by_arrangement_10kb.csv \
  /share/guerrerolab/baturne5/dgrp_pubdata/dgn3r_payne/results/empirical_100kb.tsv \
  --mutation-rate 1.3e-9 \
  --inversion-start 12257931 \
  --output-dir /share/guerrerolab/baturne5/laics_output/real/parameters_dros_20261130_123603_747732/pi_comparison_mu1p3e9
```

## Claims the next agent should not make

- Do not call the completed run a faithful Kapopoulou demographic simulation.
- Do not infer natural inversion frequency from the balanced sample counts.
- Do not fit the dadi ancestral size directly to the observed inversion pi and
  then call it the published demographic model.
- Do not use `5.49e-9` with the published absolute Kapopoulou sizes and times
  without consistently rescaling the entire dadi model.
- Do not interpret masked WA-ST estimates as threshold-passing primary results.
- Do not claim the effective-flux ABC has run; only its analysis tool and config
  are implemented and tested.
- Do not claim a common flux multiplier separately estimates gene conversion
  and double recombination.
- Do not remove or duplicate the 2.6-TB run without explicit user direction.
