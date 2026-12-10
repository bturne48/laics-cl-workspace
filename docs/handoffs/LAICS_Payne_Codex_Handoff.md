# CODEX HANDOFF — LAICS empirical validation using Drosophila In(3R)P (Payne)

## Objective
Build a reproducible HPC pipeline to compare empirical windowed population-genetic statistics from Drosophila melanogaster Drosophila Genome Nexus (DGN) sequences against LAICS inversion simulations under a published Zambia–West Africa demographic model. **Start with empirical 100-kb nucleotide diversity (pi)**, then dxy, FST, and LD (r^2). No empirical ARG/coalescent inference is needed for the first validation.

## Input files supplied separately (make paths configurable)
- `LAICS_In3RP_Payne_61_genome_download_manifest.tsv`: authoritative 61-sample selection; one row per genome, with population, stock ID, library ID, SRA accession, genome type, arrangement, original source row, chromosome coverage, and raw inversion calls.
- `LAICS_In3RP_Payne_61_genome_download_manifest.xlsx`: same selection plus notes.
- `DGN_individual_genomes_2025.xls`: original DGN metadata; can be consulted for validation.
- `demes_dmel_kapopoulou2018.yaml`: *provisional translation* of the published demographic model; carefully audit LAICS parser and migration semantics before trusting simulated results.

## Study design and exact sample counts
- Species: `D. melanogaster`.
- Reference coordinates: **FlyBase Release 5 (dm3), chromosome arm 3R**.
- Target: `In(3R)P` / Payne, published boundaries **3R:12,257,931–20,569,732** (~8.31 Mb).
- **Coordinate convention warning:** these published coordinates may be given as 1-based positions. An inclusive interval has 8,311,802 bases, while subtracting endpoints gives 8,311,801. Previous LAICS config used `InversionRange: "0 8311801"`. Before extraction or simulation, inspect LAICS endpoint semantics and choose one coherent mapping, recording it explicitly. Do not silently mix 1-based inclusive and 0-based half-open boundaries.
- Deme `pop0`: Zambia (`ZI`), **first 20 eligible ST + first 20 eligible INV** in original DGN spreadsheet order.
- Deme `pop1`: pooled West Africa (`CO` Cameroon, `GA` Gabon, `GU` Guinea, `NG` Nigeria), **all 11 eligible ST + 10 eligible INV**.
- Total **61 individual genomes: 31 ST and 30 INV**.
- Exclude other known overlapping 3R inversion carriers (notably `In(3R)K`) and ambiguous inversion calls, as established in the supplied manifest.
- Three of the 21 West African samples are homozygous-chromosome-line genomes rather than haploid embryos (`CO16-3`, `GU11-3`, `GU3-3`); flag for QC and provide a haploid-only sensitivity check (West Africa then 10 ST + 8 INV).
- Zambian 20/20 arrangement balance is *intentional ascertainment*, not natural arrangement frequency. Do **not** assign 0.5 as Zambian inversion frequency in LAICS solely because the sample is balanced. Estimate population frequencies from the original, larger genotype set, and document whether frequencies are unconditional or conditional on exclusion of the other 3R inversions.
- This sample set was selected by first eligible rows, NOT random sampling. Fine for a pilot; add seeded random-subset sensitivity analysis later.

## Demography
Published model: Kapopoulou et al. 2018, *The Demographic History of African Drosophila melanogaster*, DOI: https://doi.org/10.1093/gbe/evy185 . It models Zambia versus pooled West Africa (Cameroon, Gabon, Guinea, Nigeria) with a split, population growth, and asymmetric migration. The attached Demes file lists estimated parameters, including split ~720,050 generations (72,005 years at 10 generations/year), ancestor Ne ~1,525,061, exponential growth in both descendant populations, and low per-generation migration rates. Original paper assumed mutation rate **mu = 1.3e-9 per base per generation**.

**Audit before simulation**: confirm these parameters and migration direction/scaling against the paper's Figure 3/supplement; confirm whether LAICS currently implements Demes exponential sizes correctly and preserves migration rates of order 1e-6 rather than rounding to zero. Never assume a valid Demes YAML means LAICS executed the intended demography. Also set inversion age, ancestral/current arrangement frequency, crossover/gene-conversion flux rates, and recombination map with cited or declared provisional values; do sensitivity analyses.

## Data source — do NOT start from SRA unless necessary
Use DGN prealigned **SEQ** consensus archives at https://johnpool.net/genomes.html :
- Zambia ZI: `https://pooldata.genetics.wisc.edu/dpgp3_sequences.tar.bz2` (DPGP3 SEQ, ~5.6 GB; MD5 `906d282740a56e5273a4cbc5abfb61f9`)
- West Africa: `https://pooldata.genetics.wisc.edu/dpgp2_sequences.tar.bz2` (DPGP2 SEQ, ~3.7 GB; MD5 `d1effb9920a96d936a816b37f92aaeac`)
- DGN IBD/admixture **masking package** on the same page (`https://johnpool.net/masking.zip`).

DGN consensus sequence files are **one headerless single-line sequence per individual chromosome arm**, reference-positioned on Release 5, containing `A/C/G/T/N` only. Insertions relative to reference are clipped; deletions and low-quality/heterozygous sites are `N`. These are not conventional FASTA files. Record naming after listing the archives (`tar -tjf ... | head` and `... | grep '3R'`), then extract only the manifest's chromosome-3R entries, using the **stock/library** identity rather than treating SRA accession as the DGN filename. Do not concatenate the genome arms or mistake `N` for a nucleotide. The supplied SRA accessions are provenance/fallback, not required reads. Use an HPC scratch/project directory, not the small home quota.

Suggested initial commands, once directory/permissions are established:
```bash
wget -c https://pooldata.genetics.wisc.edu/dpgp3_sequences.tar.bz2
wget -c https://pooldata.genetics.wisc.edu/dpgp2_sequences.tar.bz2
printf '906d282740a56e5273a4cbc5abfb61f9  dpgp3_sequences.tar.bz2\nd1effb9920a96d936a816b37f92aaeac  dpgp2_sequences.tar.bz2\n' | md5sum -c -
tar -tjf dpgp3_sequences.tar.bz2 | grep '3R' | head
tar -tjf dpgp2_sequences.tar.bz2 | grep '3R' | head
```
Do not bulk-extract unnecessarily. Investigate DGN scripts for IBD and admixture masks; apply consistently, preserving original and masked versions and reporting callable sites. Verify any mask coverage effects and ascertainment near the inversion.

## Pipeline implementation (desired order)
1. Read/validate manifest TSV. Assert unique library/stock combinations; 20/20 ZI and 11/10 pooled WA; required 3R data; no prohibited overlap/ambiguous calls. Output samples-by-group QC table and country composition.
2. Download/validate DPGP2 and DPGP3 SEQ archive checksums. Discover filename conventions by listing archive contents; match all 61 manifest rows unambiguously to 3R sequences. Report missing IDs/files rather than quietly substituting samples.
3. Extract only 3R consensus sequences needed. Correctly map release-5 genomic positions to sequence indices; slice the Payne interval after checking coordinate conventions and that raw sequences have expected 3R reference length. Save a consistent sample-aligned analysis representation (e.g., FASTA with added IDs/newlines, or a per-site matrix), keeping N as missing.
4. Apply and record IBD/admixture masks when appropriate, and compare masked/unmasked sensitivity. Quantify overall and per-100-kb missingness by sample and group. Choose an explicit minimum callable-site rule; omit/flag windows that fail rather than treating N as reference.
5. Generate nonoverlapping **100-kb windows relative to inversion start** with genomic and LAICS-relative coordinates; retain/flag last short window. For each window calculate at least:
   - `pi`: within each of 4 deme x arrangement groups, pairwise nucleotide diversity (per site; handle missing/callability explicitly).
   - `dxy`: between ST and INV within each deme; optional between deme pairs.
   - `FST`: ST versus INV within each deme; Zambia versus WA (possibly separately by arrangement), with an explicitly named estimator and denominator/callability conventions.
   - `r2`: SNP-pair squared correlation of alleles **within a single group** (do not pool populations or arrangement classes for the primary LD comparison). Report distance bin, SNP/MAF filters, eligible pairs, and strong sample-size sensitivity (WA n=10/11). Consider distance-decay curves as well as per-window averages.
6. Build/verify a valid LAICS parameter file with pop0 ZI 20 ST/20 INV; pop1 pooled WA 11 ST/10 INV; inversion length mapped consistently. **Keep inversion frequency separate from sample counts.** Audit demographic growth/migration implementation and record LAICS commit, parameters, and seed. Start with small test replicates, then enough independent simulation replicates for confidence intervals.
7. Parse LAICS tree sequences. For expected pi and dxy, tskit branch-mode statistics multiplied by `mu` can produce expectations from genealogies, *provided sample sets, windows, normalization and units are aligned*. Branch diversity reflects total pairwise branch length (2*TMRCA for contemporaneous haploids), so **do not multiply by 2 again**. For SNP-based FST and r2, overlay neutral mutations (e.g., using msprime) and calculate with the same statistic/filtering as empirical; branch-mode FST if used must be explicitly justified and cannot substitute for a SNP-based LD calculation.
8. Plot empirical versus simulated 100-kb pi (first), followed by dxy/FST/r2, with simulation replicate intervals. Report absolute level and position-dependent trends across the inversion, not only visual resemblance. Contrast all 4 groups; mark windows with low callability or insufficient SNP pairs. Keep empirical and simulated sampling schemes identical or demonstrate weighting/sensitivity for population-wide statistics.

## Suggested files/deliverables
- `scripts/01_validate_manifest.py`
- `scripts/02_extract_dgn_3R.py` (and archive download job)
- `scripts/03_mask_and_qc.py`
- `scripts/04_empirical_window_stats.py`
- `scripts/05_laics_expected_stats.py`
- `scripts/06_plot_validation.py`
- `config/analysis.yaml` (paths, coordinate conventions, window size, masking and filters, mu, random seeds)
- `config/laics_parameters.yaml` and checked Demes YAML
- `results/sample_qc.tsv`, `results/empirical_100kb.tsv`, `results/simulated_100kb.tsv`, `figures/pi_validation.pdf`, provenance README/log, explicit QC checks

## Work request to Codex
**First inspect LAICS repository/parameter parser and the four supplied input files.** Summarize the exact file-naming pattern, 3R availability, missingness/masking issues, coordinate convention, and whether LAICS really implements the published Demes growth/migration rates. Then implement the empirical 100-kb pi pipeline as the first end-to-end deliverable. Avoid reestimating demographic history or downloading all 61 raw SRA FASTQs unless DGN consensus data prove unusable. Do not fabricate parameter values or claim simulations are faithful until audited.

## Scientific notes
- The Kapopoulou demography was inferred from inversion-filtered, putatively neutral loci. It is background demography rather than a direct fit to these inversion-bearing samples.
- Large, old, linked inversion regions can deviate from a purely neutral LAICS prediction because of linked selection and arrangement frequencies/history. Disagreement is informative but not an automatic LAICS failure.
- These are observational empirical comparisons, not independent validation of coalescent times. The first direct test is observed pi vs mutation-scaled simulated branch lengths.

## Primary references
- Kapopoulou et al. (2018): https://doi.org/10.1093/gbe/evy185
- Drosophila Genome Nexus downloads, metadata, masking and file descriptions: https://johnpool.net/genomes.html
- Published 3R inversion breakpoints (including overlapping 3R K/P): https://pmc.ncbi.nlm.nih.gov/articles/PMC8248982/
