# Proposed `SMC_input/parameters_mosq.yaml` changes (brief 04, task 7)

Proposal only. Nothing in the LAICS repo has been edited. Written 2026-12-09.

Polarity: 2La is ancestral and 2L+a is derived (Sharakhov et al. 2006,
https://doi.org/10.1073/pnas.0509683103). The PEST reference genome carries 2L+a.
LAICS's "inverted" arrangement is the one that collapses at the origin, so it is
**2L+a**, and LAICS "standard" is **2La**.

## Proposed values

```yaml
InversionRange: "0 21641475"   # 2L:20,524,058-42,165,532 AgamP3, 1-based inclusive; was 0 21640000

Demes:
  cameroon_savanna:
    inversion_frequency: 0.423077   # f(2L+a, derived); was 0.576923 = f(2La)
    samples:
      standard: 66                  # 2La (ancestral) chromosomes, 33 kt_2la=2 homokaryotypes
      inverted: 38                  # 2L+a (derived) chromosomes, 19 kt_2la=0 homokaryotypes

  uganda:
    inversion_frequency: 0.378641   # was 0.621359
    samples:
      standard: 80                  # 40 homokaryotypes
      inverted: 30                  # 15 homokaryotypes

  root:
    inversion_frequency: 0.40       # present-day pooled proxy 155/388 = 0.3995, not an ancestral estimate
```

Notes:
- The sample counts match the stage-1 (homokaryotype-only) empirical chromosome
  counts. If heterokaryotype chromosomes are added later (task 5), they would rise
  to Cameroon 105 2La / 77 2L+a and Uganda 128 2La / 78 2L+a, if every
  heterokaryotype passes phasing checks.
- The frequencies come from all individuals (codes 0, 1 and 2), not only the
  sampled homokaryotypes.
- More samples per replicate means longer LAICS runtimes. Check the cost before
  launching 1,000 replicates.
- Do not run until brief 01's size-unit and growth fixes land.

## Values not changed here, flagged

- `InversionAge: "2353800"` still has no documented source. See below.
- `BasesPerMorgan: "1e8"` assumes 1 cM/Mb. Stump et al. 2007
  (https://pubmed.ncbi.nlm.nih.gov/18092999/) report about 2.0 cM/Mb in
  homokaryotypes, which would be `5e7`. Worth a decision.
- The gene-flux rates are still placeholders taken from *D. pseudoobscura*.

## Sources searched for the age of 2L+a (PubMed, 2026-12-09)

No source found gives an explicit age in generations or years for 2L+a. The
candidates to read in full:

| Source | What it offers |
|---|---|
| Sharakhov et al. 2006, PNAS, https://doi.org/10.1073/pnas.0509683103 | Single origin of 2La (one breakpoint structure across species). Polarity only, no date. |
| Fontaine et al. 2015, Science, https://doi.org/10.1126/science.1258524 | Species branching order and introgression across the complex. The 2La region tracks the species tree. Any 2L+a age would be relative to species split times. Check the supplement for dated splits. |
| Thawornwattana et al. 2018, MBE, https://doi.org/10.1093/molbev/msy158 | Multispecies-coalescent divergence times (τ in substitution units) for the complex. Says the species tree "agrees with the chromosome inversion phylogeny". τ/μ could bracket when 2L+a arose. |
| White et al. 2007, PLoS Genet, https://doi.org/10.1371/journal.pgen.0030217 | 2La vs 2L+a divergence and polymorphism data. Could support a divergence-based age (dXY − π)/2μ. |
| Xia et al. 2008, J Comput Biol, https://doi.org/10.1089/cmb.2008.0076 | Ancestral arrangements from outgroups. Polarity, no date. |

A rough internal check, not a published estimate: with the stage-1 values
(dXY ≈ 0.01077, π ≈ 0.0068), net divergence is about 0.004. That is about 2μt.
With μ = 3.5e-9 per generation (the Ag1000G Phase 1 value), t ≈ 0.57M
generations. This ignores gene flux, which lowers dXY, so it is a minimum.
Gene flux is the parameter LAICS is meant to explore, so this number must not
be fed back in as the age.
