# Brief 03: Deer mouse inv3.0 empirical audit

Read `00_shared_context.md` first. Also read
`/share/guerrerolab/baturne5/deer_mouse_gulf_islands/handoff.txt`.

## Goal

The deer mouse case currently matches 5 of 6 whole-inversion statistics
within 3–5%, but those averages hide problems. Find out what the empirical
data actually show before the case goes into the paper. Then rerun LAICS once
brief 01 lands.

The project root `/share/guerrerolab/baturne5/deer_mouse_gulf_islands` is
**not** a git repo. Do not overwrite existing outputs; write new ones in a new
subdirectory.

## What the data show (5-kb windows, binned into tenths of inv3.0)

Published interval: NC_056010.1:96,980,242–101,495,907 (1-based).

Mean π by tenth of the interval, from `windowed.within_genotype.tsv`:

| Group | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 |
|---|---|---|---|---|---|---|---|---|---|---|
| Pender INV-INV | .0049 | .0017 | .0003 | .0017 | .0008 | .0010 | .0027 | .0057 | .0076 | .0078 |
| Saturna INV-INV | .0022 | .0024 | .0003 | .0026 | .0013 | .0010 | .0017 | .0042 | .0081 | .0074 |
| Saturna ST-ST | .0002 | .0075 | .0003 | .0001 | .0038 | .0017 | .0056 | .0078 | .0087 | .0084 |
| Pender ST-ST | .0068 | .0063 | .0064 | .0066 | .0051 | .0050 | .0079 | .0088 | .0081 | .0091 |

dXY between ST/ST and INV/INV (`windowed.pairwise.tsv`) is about 0.016 over
the left 70% and drops to about 0.008–0.010 over the right 30%. This holds in
all three populations.

LAICS's flux profile is symmetric, so it cannot produce this right-end
pattern.

## Tasks

1. **Saturna ST/ST.** These are only 2 mice: FSB86 and FSB65 (4 chromosomes).
   - For each mouse, compute per-window heterozygosity, plus divergence
     between the two mice, inside the inversion and in the flanks.
   - Determine whether they carry the same haplotype.
   - Check Howell et al. 2025's supplement for relatedness exclusions. Also
     confirm that both are distinct biological mice, not technical-replicate
     libraries.
   - Conclude whether empirical Saturna π_ST is a sampling artifact. Draft
     paper wording either way.
   - For comparison, Pender's ST/ST mice are FSB119 and FSB110, and Maple
     Ridge has one (FSB51).
2. **The right ~30%.**
   - Locate the change point in dXY and in INV π.
   - Compare it with the Harringmeyer & Hoekstra 2022 breakpoints.
   - Use windowed PCA or per-SNP genotype plots by karyotype to tell apart:
     a misplaced breakpoint, a second or complex rearrangement, a
     high-exchange region, or karyotype misassignment.
   - Propose coordinates for a "differentiated core".
3. **Accessibility.** π and dXY currently divide by physical window length.
   - Build callable-site denominators (from the gVCFs or depth filters), to
     match the fly pipeline's aggregate pairwise-complete estimator.
   - First fix the stale `popgen.python` path in `config.yaml`; see the
     handoff.
4. **Rerun LAICS** after brief 01's size fix, and after the user chooses the
   demographic model.
   - Configs: `SMC_input/parameters_mice.yaml` and `demes_mice.yaml`. Their
     sizes are Moments diploid Ne; leave them unchanged once param.py doubles.
   - Current file: the two-island model from Howell et al. Fig. S25.
   - Alternative: Howell et al. Fig. 8, the three-population best fit (via
     PubMed full text, https://doi.org/10.1093/molbev/msaf254):
     - ancestral island Ne 255,958; ancestral mainland Ne 579,644
     - island–mainland split at 2,565,592 generations, with m = 6.75e-6
       until 5,090 generations ago
     - Saturna–Pender split at 5,090 generations; Saturna Ne 18,607,
       Pender Ne 14,984
     - Saturna–Pender m = 1.63e-7
     - Maple Ridge shrank more than 8-fold at 5,090 generations
     - μ = 5e-9
   - Compare whole-inversion values, core-only values, and windowed profiles.
     Profiles were the next figure goal in the LAICS handoff.
   - The 132k-generation age was calibrated under the old units, so expect it
     to move.

## Done when

- A short report answers tasks 1–3, with figures.
- There is an updated empirical statistics table (core and whole inversion).
- There is a recommendation for how the mouse case should appear in the
  paper.

## Do not

- Rerun demographic inference.
- Call the other five inversions.
- Delete BAMs or FASTQs.
- Edit LAICS repo code; that belongs to brief 01.
