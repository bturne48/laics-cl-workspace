# LAiCS: coalescent simulation of locally adapted inversions

> **Draft README (Dec 2026).** It replaces `README_old.md`, which predates the SMC/tskit
> integration and the Slurm and grid-search tooling. It describes the code as it is in this
> folder (based on `guerreror/laics` `smc-integration` @ `c87f08c`, plus later work).

LAiCS simulates genealogies for sequences in and around a polymorphic chromosomal inversion
maintained by migration–selection balance (Guerrero et al. 2012). The inversion mainly acts
on recombination. Standard (ST) and inverted (INV) chromosomes exchange material only through
**gene flux** (heterokaryotypic gene conversion and double crossovers), while homokaryotypes
recombine normally.

By specifying demography, inversion frequencies, samples and
gene-flux rates, LAICS will output **tskit `.trees` files**: one per replicate, with each file holding every
marginal tree across the region in that replicate. Summary statistics (π, dXY, TMRCA) and any inference, such
as ABC, are computed downstream from those files.

---

## Contents

| Path | What it is |
|---|---|
| `src/` | C++ simulator, plus `param.py`, the Python front end that every run goes through |
| `third_party/` | vendored `tskit` C library and `nlohmann/json` (no install needed) |
| `SMC_input/` | SMC configs as pairs, plus controls for slurm mode `slurm_adv.yaml` |
| `ARG_input/` | ARG-mode config pair |
| `tools/` | batch runner, Slurm submitter, and downstream `.trees` analysis scripts |
| `tests/` | Python tests for the launcher and tools |
| `validation/` | ARG validation runs (balancing selection, homokaryotypic GC) *probably remove before final version |
| `executables/` | compiled build output |

Two modes:

- **SMC** (`labp_smc`) uses a sequentially Markov coalescent
  along the simulated region and writes tskit tree sequences.
- **ARG** (`labp_v21`) is a full-ARG simulator at fixed marker positions.

---

## Build

The Makefile builds with the active conda environment (`$CONDA_PREFIX`); without one, it
falls back to Homebrew paths on macOS.

```bash
# one-time: an environment with a C/C++ compiler, yaml-cpp, and the Python deps
conda create -p <env> -c conda-forge cxx-compiler c-compiler yaml-cpp \
      python demes numpy pyyaml tskit matplotlib
conda activate <env>

cd simulator
make compile        # builds tskit C objects into build/ and writes executables/labp_smc
make compile-arg    # optional: ARG executable, executables/labp_v21
```



Rebuild after any change in `src/*.cpp`/`*.h`. Binaries aren't tracked; each machine builds
its own.

---

## Running

Every run goes through `src/param.py`. It reads the demes file, works out the population tree,
speciation/demography schedule and migration matrices, then calls the executable. 

Reminder: you will need to enter your conda env before running, whether on slurm or locally

```bash
conda activate <env>
```

### One config pair, locally

```bash
python src/param.py --mode smc \
    --config SMC_input/parameters_dros.yaml \
    --demes  SMC_input/demes_dros.yaml \
    --output-dir batch_outputs/dros_test
```

### Every pair in `SMC_input/`

```bash
make run-smc        # = python tools/run_smc_batch.py --input-dir SMC_input --output-dir batch_outputs
```

Naren's thing ^, he'll write about it

### On Slurm 

Add these lines to any parameter yaml file, then launch exactly as in the local example. `param.py`
spots `SlurmMode` and hands off to `tools/submit_smc_slurm.py`:

```yaml
SlurmMode: "1"
SlurmConfig: "slurm_adv.yaml"   # resolved relative to the parameter file
```

`slurm_adv.yaml` (all optional):

| Key | Default | Meaning |
|---|---|---|
| `Cores` | 10 | number of array tasks; replicates are split evenly across them, one CPU each |
| `MemoryPerTask` | `8G` | `--mem` per task |
| `TimeLimit` | `00:20:00` | `--time` per task |
| `Partition`, `Account` | cluster default | |
| `OutputRoot` | `batch_outputs/` | where run folders are created. **Use scratch (`/share/...`) for big runs** |


Task outputs aren't merged automatically. Analysis tools should take the run folders and read all
`task_*/smc_trees/*.trees`.


### Grid search (one parameter at a time)

```yaml
GridSearch:
  InversionAge: ["100000", "150000", "200000"]
```

Each listed value is a separate scenario, with all other settings at baseline. This is **not a
Cartesian product**. The baseline itself runs only if its value is in the list; it then gets
the plain folder name, and other values get suffixed names. Keys are dotted YAML paths, so you can target nested values such as
`Demes.pop0.inversion_frequency`, or a demes field by deme name. `GridSearch` can go in either
file. Grid search works both locally and in Slurm mode.

---

## Configuration

### Demes file (`demes_<name>.yaml`)

This is a standard [demes](https://popsim-consortium.github.io/demes-spec-docs/) graph. LAiCS
takes population sizes, splits and merges, size changes over time, and migration from it.
`param.py` converts the graph into the simulator's speciation and demography schedule, and
writes time-varying migration matrices that are adjusted for population size and inversion
frequency.

- Present-day demes (`end_time: 0`) become population indices: demes named `pop0, pop1, …`
  first, in numeric order, then any others alphabetically. Sample order and `.trees` population
  IDs follow that order.
- **Not supported:** admixture or pulses (demes with more than one ancestor).
- Events at exactly the same time haven't been fully checked. Avoid them, or confirm the
  output in `run_details.txt`.

### Parameter file (`parameters_<name>.yaml`)

| Key | Default | Meaning |
|---|---|---|
| `Seed` | 1 | RNG seed (in Slurm mode, task *i* uses `Seed + i`) |
| `NumberOfReplicates` | 1 | replicates, i.e. `.trees` files |
| `KingmanCoal` | 1 | `1` event-driven Kingman approximation, `0` generation by generation |
| `InversionAge` | 0 | generations since the inversion arose. At that time, going back, INV lineages move to the standard background in `pop0` and gene flux stops. `0` = no origin (equilibrium) |
| `InversionRange` | `"0 1e3"` | inversion span `"left right"` in bp, relative to the simulated region |
| `BasesPerMorgan` | 1e8 | recombination scaling (1e8 = 1 cM/Mb) |
| `HomokaryotypicGeneConversionRate` | 0 | gene conversion in ST/ST and INV/INV (per bp per gen) |
| `HeterokaryotypicGeneConversionRate` | 0 | gene conversion between ST and INV (alias `GeneConversionRate`) |
| `DoubleRecombinationRate` | 0 | double-crossover exchange between ST and INV |
| `TractSize` | 200 | gene-conversion tract length (bp) |
| `RandomSample` | 0 | `0`: exact ST/INV counts per deme; `1`: one total per deme, split binomially by frequency |
| `Demes` | | per-deme inversion frequency and samples (see below) |
| `TreeOutputDirectory` | output dir | write `smc_trees/` to another root, e.g. scratch |
| `HopInformation` | 0 | `1` also writes `smc_hop_trace.csv` and `smc_hop_events.csv` (debugging) |
| `SlurmMode`, `SlurmConfig`, `GridSearch` | | see above |

Inversion frequencies and samples per deme, including internal (ancestral) demes:

```yaml
Demes:

  pop0:
    inversion_frequency: 0.67
    samples: 
      standard: 20
      inverted: 20

  pop0:
    inversion_frequency: 0.45
    samples: 
      standard: 20
      inverted: 20

  pop01:
    inversion_frequency: 0.33
    samples: 
      standard: 20
      inverted: 20
  
  root:                       
    inversion_frequency: 0.1 
```

Every present-day deme needs `inversion_frequency`. Every internal deme that is a parent in a
split needs one too, either here or in the older `AncestorFrequencies: {name: F}` mapping.

<!-- **Older and ARG-only keys:** `InversionFrequency`, `pop0: "nST nINV"`, `MigrationRate` and
`AncestorFrequencies` are still accepted. The `Demes:` block and the demes file are preferred.
`Phi`/`RandPhi` no longer do anything, because gene flux now comes from the three rates above.
`FixedSNPs`, `RandomSNPs`, `SiteNodePositions` and `MSOutput` only apply to ARG mode; SMC
ignores them. -->

### Example configs in `SMC_input/`

| Pair | System |
|---|---|
| `*_dros.yaml`, `demes_dmel_kapopoulou2018*.yaml` | *D. melanogaster* (Kapopoulou et al. 2018 demography; Zambia-only variant) |
| `*_mosq.yaml` | *Anopheles* 2La |
| `*_mice.yaml` | deer mouse inv3.0 (Pender/Saturna) |
| `demes_balancing_selection.yaml`, `parameters_arg_balancing.yaml` | balancing-selection validation |
| `*_4.yaml`, `*_5.yaml`, `parameters.yaml` | generic examples |
<!-- | `abc_*_gene_flux.yaml` | configs for `tools/abc_gene_flux.py` | -->

---

## Reading the output

- Sample nodes are at time 0. Each sample node's `population` matches the deme order above.
- **Arrangement isn't stored in the tree sequence.** Within each population, samples are
  ordered *standard first, then inverted*, using the counts in the parameter file. The tools
  rebuild ST/INV groups from the per-task `parameters.yaml` (`--arrangements-config`), and
  check that they agree with the population IDs.
- Branch lengths are in generations. For expected π, multiply mean pairwise TMRCA × 2μ; the
  tools do this when given `--mutation-rate`.

### Analysis tools (`tools/`)

| Script | Purpose |
|---|---|
| `mean_tmrca_windows.py` | mean pairwise TMRCA in genomic windows across replicates |
| `mean_tmrca_windows_by_population.py` | the same, split into ST-ST / INV-INV / ST-INV within each population, with optional plot |
| `plot_whole_inversion_replicate_distributions.py` | per-replicate whole-inversion π and dXY distributions, optionally against empirical values |
| `summarize_pairwise_trees.py`, `summarize_pair_category_batch.py`, `merge_pair_category_batches.py` | pairwise / pair-category TMRCA summaries for batched runs |
| `plot_pairwise_pi_scenarios.py` | overlay expected π for ST/ST, ST/INV, INV/INV runs |
| `compare_dros_empirical_pi.py` | Drosophila: simulated arrangement π vs empirical DGN π |
| `abc_inversion_age.py`, `abc_gene_flux.py` | optional rejection ABC over a grid of runs (downstream use, not part of the simulator) |
| `materialize_smc_batch.py`, `materialize_pairwise_replicate.py` | write deterministic sub-configs from a larger config |
| `plot_arg_expected_pi.py`, `plot_arg_homokaryotypic_gc.py`, `arg_tree_generation.py` | ARG-mode outputs and validation (`make run-arg`, `make render-arg`) |

The `.trees` readers take a run folder; the window and distribution scripts also accept
`--cores`. See `--help` on each script.

---
<!-- 
## Tests

```bash
python -m unittest discover tests     # or: python -m pytest tests/
```

--- -->

## Notes and caveats

- Tree output gets large fast: 10,000 replicates over a multi-Mb inversion came to about
  2.6 TB. Send big runs to scratch with `OutputRoot`/`TreeOutputDirectory`, and keep compact
  summaries rather than raw trees when you can.
- Rerunning into the same output directory **deletes** the old `smc_trees/` there first.
- `make delete-op` removes stray `genetree_*` files from the repo root (from ARG runs).
- Slurm launchers here (`laics*.slurm`, `analyze_*.slurm`) and `slurm_adv.yaml`
  `OutputRoot` contain user-specific paths. Edit them before use.
