# Resequencing workflow

The workflow graph is deliberately gated:

1. `metadata_check` validates the 83 libraries, 79 biological samples, three
   populations, 24 chromosomes, four technical replicates, and six inversions.
2. `input_check` requires all 166 nonempty FASTQs and HU_Pman_2.1.3.
3. `pilot` processes FSB5 (Maple Ridge), FSB60 (Saturna), and FSB103 (Pender).
4. `align_all` processes all libraries and writes FastQC/flagstat evidence.
5. `gvcf_all` runs GATK HaplotypeCaller for each biological sample and
   inversion interval.
6. `joint_call_all` jointly genotypes the 79 primary biological samples once
   per inversion, applies published site filters, selects biallelic SNPs, and
   masks genotypes outside DP 8--52 or GQ 25.
7. `popgen_inv3` uses the authors' published inversion assignments and
   scikit-allel to calculate breakpoint-anchored 5-kb statistics and plots for
   inv3.0. `popgen_all` generalizes the same analysis to all six inversions once
   their validated VCFs exist.

The four independently prepared duplicate libraries remain available as BAMs
for concordance checks. Production calling uses the primary library for each of
the 79 biological samples and excludes duplicate libraries rather than merging
them.

Windowed outputs include paper-matched pi for the homozygous arrangements and
dXY between them, plus clearly labeled exploratory INV-ST, Tajima's D,
observed-heterozygosity, and Hudson-FST summaries. Statistics are emitted both
for the pooled 47-sample published set and separately by population. The plot
set retains a paper-matched homozygote-only panel and adds a separate
population-faceted panel containing ST-ST, INV-ST, and INV-INV. The
published inversion start anchors each 5-kb grid; the authors' original script
implicitly anchored windows to the first retained SNP.

`popgen_inv3_flanked1mb` analyzes 1 Mb on each side of the published inv3.0
breakpoints. It reuses the completed 100-kb flank calls, calls only the
additional outer 900 kb per side, applies the same filters, concatenates those
SNPs with the validated 100-kb flanks and exact-interval VCF, and redraws the
statistics with both breakpoints marked. The exact-interval and 100-kb callsets
and plots remain unchanged.

## Empirical LD decay

`empirical_ld_inv3_preview` estimates average unphased pairwise r-squared in
non-overlapping 10-kb distance bins from 1 bp through 1 Mb, separately for the
17 unrelated Maple Ridge, 10 Pender, and 20 Saturna mice. The statistic is the
squared correlation between diploid alternate-allele dosages, equivalent to
PLINK 1.90's default `--r2` statistic. Sites with any missing genotype in the
population are removed. The literal published `--mac 1` threshold is retained
by default; because PLINK's lower bound is inclusive, set `min_mac: 2` to
literally exclude singleton alleles.

The implementation avoids potentially enormous pairwise LD files. It uses all
pairs when a distance bin contains at most 50,000 eligible pairs and otherwise
draws a reproducible uniform sample of 50,000 pairs without replacement. The
table records both the exact number of possible pairs and the number evaluated,
and the metadata JSON records the seed and every filter. Applying the same
settings to LAICS output provides a directly matched empirical/simulated
comparison.

The preview target uses the completed inv3.0 VCF and is therefore expected to
show inversion-associated LD, not the neutral genome-wide empirical curve in
Supplementary Figure S13. For the paper-matched demographic comparison, invoke
`scripts/estimate_empirical_ld_decay.py` on the unrelated, neutral, masked
genome-wide VCF when that callset is available, followed by
`scripts/plot_empirical_ld_decay.py`.

The existing inversion-only preview can be submitted with:

```bash
sbatch --job-name=deer_mouse_inv3_ld \
  run_snakemake.sh --profile profiles/slurm empirical_ld_inv3_preview
```

For a future empirical or LAICS VCF, the reusable calculation is:

```bash
/usr/local/usrapps/guerrerolab/baturne5/envs/bcftools/bin/python \
  scripts/estimate_empirical_ld_decay.py \
  --vcf INPUT.vcf.gz \
  --sample-manifest ../../metadata/source/published_inversion_genotypes.tsv \
  --populations maple_ridge,pender,saturna \
  --max-distance-bp 1000000 --bin-size-bp 10000 \
  --pairs-per-bin 50000 --min-mac 1 --seed 20261113 \
  --output empirical_ld_decay.tsv \
  --metadata-output empirical_ld_decay.metadata.json
```

The sample manifest must have `Sample` and `Population` columns. The plotter
then consumes the resulting TSV and writes the empirical-only PNG/PDF.
