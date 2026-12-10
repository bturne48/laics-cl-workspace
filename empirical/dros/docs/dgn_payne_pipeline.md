# DGN In(3R)P empirical pipeline

This workflow extracts the 61 manifest-selected chromosome-3R DGN consensus
sequences, applies the supplied DGN IBD and admixture intervals, and calculates
nonoverlapping 100-kb nucleotide diversity within ZI-ST, ZI-INV, WA-ST, and
WA-INV. Raw SRA reads are neither needed nor used.

## Coordinate contract

The published dm3 interval is treated as 1-based and inclusive:
`3R:12,257,931-20,569,732`. Sequence slicing uses the exactly equivalent
0-based half-open interval `[12,257,930, 20,569,732)`, which contains
8,311,802 bases. LAICS must therefore use the half-open relative range
`[0, 8,311,802)`, configured as `InversionRange: "0 8311802"`. There are 83
full 100-kb windows and one final 11,802-bp window.

DGN mask-table intervals are interpreted as 1-based inclusive; a subset of IBD
rows uses `0` as a chromosome-left sentinel, which is clipped to sequence index
zero. The legacy DGN
Perl scripts use inclusive array-index comparisons and consequently extend the
right edge by two extra bases. This implementation uses an explicit, symmetric
conversion instead: `[start - 1, stop)` for admixture and exactly 100,000 bp of
padding on both sides for IBD. Original, expanded, and clipped intervals are
written to `mask_intervals_applied.tsv`.

## Run order

Activate the LAICS Python environment (PyYAML and NumPy are required), then run:

```bash
python scripts/01_validate_manifest.py \
  /share/guerrerolab/baturne5/dgrp_pubdata/LAICS_In3RP_Payne_61_genome_download_manifest.xlsx \
  --output-dir /share/guerrerolab/baturne5/dgrp_pubdata/dgn3r_payne/results
sbatch jobs/download_dgn_archives.slurm
python scripts/02_extract_dgn_3R.py --config config/analysis.yaml
python scripts/03_mask_and_qc.py --config config/analysis.yaml
python scripts/04_empirical_window_stats.py --config config/analysis.yaml
python scripts/06_whole_arm_pi.py --config config/analysis.yaml
```

After the downloads exist, the same four stages can be submitted together with
`sbatch jobs/dgn_payne_empirical.slurm`. The job stops on the first failed
checksum, mapping, coordinate, alphabet, sample-count, or file-length check.

`01_validate_manifest.py` writes a canonical TSV rather than treating SRA/SRX
accessions as DGN filenames. `02_extract_dgn_3R.py` verifies both archive MD5s,
discovers actual member names, demands exactly one 3R member per stock, and
extracts no other chromosome arms. Each full raw 3R sequence is checked against
the expected dm3 arm length and the `A/C/G/T/N` alphabet.

Compression is detected from file contents: the official DPGP2 object is bzip2,
but the checksum-valid DPGP3 object is gzip despite its historical `.tar.bz2`
filename. The masking parser also recognizes the single repeated spreadsheet
header embedded in the official admixture table. The workbook and masking ZIP
are pinned by SHA-256 in `config/analysis.yaml`; both sequence archives are
pinned by the publisher's MD5 values.

The primary pi estimator is the total number of pairwise nucleotide differences
divided by the total callable pair-site comparisons in each group/window. This
is an aggregate pairwise-complete estimator; `N` never counts as reference or
as an allele. A row is flagged and its primary `pi` field left blank when fewer
than 50% of the maximum group pair-site comparisons are callable, while the raw
estimate remains available in `pi_unfiltered`. Masked and unmasked results are
both retained, along with the West Africa haploid-embryo-only sensitivity set.

`06_whole_arm_pi.py` streams the full 27,905,053-bp 3R sequences and calculates
arrangement-specific Zambia reference values. It applies the same IBD and
admixture masks in memory, rather than writing duplicate full-arm masked files.
Its six-row output is `whole_3R_pi.tsv` (ST, INV, and pooled Zambia for both mask
variants); the pooled values can be added to a plot
with `05_plot_empirical_pi.py --whole-arm-pi <path-to-whole_3R_pi.tsv>`. Use
`--variant unmasked` for a single unmasked panel without a panel subtitle.
Add `--hide-footnote` to omit the estimator note beneath the x-axis.

For the Zambia-only secondary summaries on the expanded interval, run:

```bash
python scripts/07_empirical_secondary_stats.py \
  --config config/analysis_1mb_flanks.yaml
python scripts/08_plot_secondary_stats.py \
  --config config/analysis_1mb_flanks.yaml
```

The differentiation table uses aggregate pairwise-complete `dXY` between the
20 ST and 20 INV chromosomes and Hudson's sequence-based `FST`; negative `FST`
estimates are retained rather than clipped. Tajima's D uses sites called in all
20 chromosomes of the relevant arrangement so its sample-size correction is
exact. Windowed LD is the mean haploid `r^2` among complete, biallelic SNP pairs
1--10 kb apart with MAF >= 0.1. SNP pairs that cross a 100-kb window boundary
are not included.

## Simulation gate

Do not launch full Kapopoulou-model simulations from this workflow yet. The
provisional Demes YAML named in the handoff was not supplied, and the current
LAICS parser implements size changes as discrete steps rather than Demes
exponential growth. Its five-decimal migration-matrix rounding also erases
rates near `1e-6`. Exact sample counts are separate from arrangement frequency:
use `RandomSample: 0`, `pop0: "20 20"`, and `pop1: "11 10"`, but do not infer
population inversion frequencies from those ascertained counts.
