# Drosophila Out-of-Africa empirical comparison

## Locked study design

- **Demographic model:** Li and Stephan (2006) African-European
  Out-of-Africa model, as encoded in LAICS `demes_dros_ooA.yaml`.
- **Empirical proxy demes:** Drosophila Genome Nexus (DGN) Zambia (`ZI`)
  and France (`FR`).
- **Inversion:** `In(2L)t`.
- **Primary comparison:** four arrangement-by-deme cells containing only
  unambiguous `ST` or `INV` genomes.
- **Preliminary balanced sample size after metadata/mask QC:** three genomes
  per cell. Five distinct French genomes have an unambiguous inverted call,
  but two have extensive official DGN masks across the inversion.

Zambia and France are empirical geographic proxies. They are not the exact
Zimbabwe and Netherlands populations from which Li and Stephan inferred the
demographic model. Consequently, this is a model-based empirical comparison,
not an exact posterior-predictive analysis of their original samples.

## Workflow

1. Census published DGN inversion calls.
2. Join DGN coverage, heterozygosity, admixture, IBD, and
   chromosome-availability metadata.
3. Rank genomes within each cell using inversion-mask fraction, total genomic
   coverage, and depth. Confirm actual 2L callable sequence after download.
4. Stage only the required chromosome 2L data through the transfer partition.
5. Calculate background PCA and empirical LD, FST, dXY, and nucleotide
   diversity across `In(2L)t` and matched background regions.
6. Run LAICS under the Li-Stephan demography with empirical sampling and
   inversion-frequency choices documented explicitly.
7. Compare empirical summaries with simulations and repeat the balanced
   selection as a sensitivity analysis.

`INV/ST`, uncertain, untested, and missing calls are excluded from the primary
homokaryotype analysis. They remain in the census.

## Files

- `scripts/build_in2lt_census.py`: extracts the ZI and FR `In(2L)t` calls from
  the official DGN inversion workbook.
- `metadata/dgn_zi_fr_in2lt_census.tsv`: one row per ZI/FR genome.
- `metadata/dgn_zi_fr_in2lt_summary.tsv`: counts by deme and call.
- `scripts/build_in2lt_qc.py`: joins individual metadata and official DGN
  heterozygosity, IBD, and admixture masks.
- `metadata/dgn_zi_fr_in2lt_qc.tsv`: one row per candidate with mask overlap
  across the release-5 In(2L)t interval (2L:2,225,744-13,154,180).
- `metadata/dgn_zi_fr_in2lt_balanced_selection.tsv`: provisional three-per-cell
  selection before direct sequence callability QC.
- `metadata/dgn_zi_fr_in2lt_balanced_selection_relaxed.tsv`: five-per-cell
  sensitivity cohort that ignores optional IBD masks for eligibility while
  retaining built-in heterozygosity and admixture masks.
- `slurm/stage_dgn_relaxed_2l.sbatch`: transfer-partition job that validates the
  official DPGP2, DPGP3, and POOL archives and extracts only the twenty selected
  chromosome-2L consensus files.

## Preliminary QC result

The three French inverted genomes retaining an unmasked In(2L)t interval are
`FR180`, `FR109N`, and `FR232N`. `FR110N` has an official IBD mask spanning the
entire inversion. `FR113N` has 28.4% heterozygosity masking and 52.2% IBD
masking, whose union covers 80.0% of the inversion.

The operational QC labels are descriptive, not literature-derived biological
cutoffs: `usable` is at most 20% masked, `review` is greater than 20% through
50%, and `poor` is greater than 50% (or lacks 2L). Official mask intervals will
be applied to sequence analyses. Final inclusion requires direct measurement
of A/C/G/T versus N callability in the downloaded 2L consensus sequences.

## Main-cohort pivot: Zambia and Raleigh

The France inverted sample contains only three independent In(2L)t lineages,
which is insufficient for a strong FST comparison. The main empirical cohort
has therefore been changed to DGN Zambia (`ZI`) and DGRP Raleigh (`RAL`). The
published calls contain 44 inverted Zambian genomes and 19 inverted Raleigh
genomes. After strict metadata and mask QC, 15 Raleigh inverted genomes remain,
supporting a balanced design of 15 genomes in each of the four cells.

The Zambia-France analysis is retained only as provenance/feasibility work; it
is not the planned main empirical comparison. A matching published
African-North American demographic model must replace the Li-Stephan
Africa-Europe model before LAICS interpretation.

