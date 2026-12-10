# laics-cl-workspace (LAICS simulator + empirical analyses)

Agent-editable workspace for the LAICS paper (Bioinformatics target).
Collaborators: `baturne5` (GitHub `bturne48`) and Dr. Guerrero (`rfguerre`, GitHub `guerreror`). Each person
works in their **own clone**, under their own Linux account, with their own Claude session.

LAICS is framed as a **simulator**, not an inference method: empirical systems are
used to show simulated patterns are consistent with real data, not to fit parameters.

## Layout
Everything here is one git repo.
- `simulator/`  the LAICS simulator, imported as plain files from
  https://github.com/guerreror/laics branch `smc-integration` @ `c87f08c` (2026-11-30).
  A second commit adds work that was uncommitted in that clone: demographic configs
  (`SMC_input/demes_dmel_kapopoulou2018*.yaml`, `*_dros/mosq/mice.yaml`, ABC configs),
  `tools/` (e.g. `abc_gene_flux.py`, `abc_inversion_age.py`, TMRCA/pi summaries), tests,
  slurm launchers, and `validation/`. Build with `make` in `simulator/`; binaries (`executables/`, `*.dSYM`) are not tracked. Upstream c87f08c also tracks Mac-only files (`executables/labp_smc` build, `labp_smc.dSYM`, `labp_v17.xcodeproj`); they were deliberately left out here.
- `empirical/`:
  - `dros/`       Drosophila **In(3R)P**, DGN, Payne et al. 61 genomes; Kapopoulou et al. 2018
    demography. Pipeline `scripts/01_…`–`08_…`, configs in `config/`, notes in `docs/`.
  - `mosquito/ag3/`             Anopheles 2La, Ag1000G phase 3
  - `mosquito/ag1000g_phase1/`  Anopheles 2La, Ag1000G phase 1 (Uganda etc.)
  - `mosquito/old/`             superseded scripts, kept for reference
  - `mouse/`      deer mouse (Gulf Islands, *P. maniculatus*) inv3.0: Snakemake reseq pipeline
    (`workflow/`), sample/source metadata, ENA/SRA download scripts (`data_download/`).
    Paths in `workflow/config/config.yaml` and `config/runs.tsv` point at the `/share` project
    root; LAICS mouse configs are `simulator/SMC_input/*_mice.yaml`.
  - `paper/`      `paper.tex`, `briefs/` (per-system task briefs), figure scripts
  - `envs/`       conda environment YAMLs (export here; envs themselves are not portable)
- `docs/handoffs/`  project handoffs; read the relevant one before working on a system
  (Drosophila: `DROS_LAICS_PROJECT_HANDOFF_2026-12-09.md`; deer mouse:
  `deer_mouse_handoff_2026-12-09.txt`).

## Data locations (not in git)
| Data | Path | Notes |
|---|---|---|
| DGN 3R data + empirical results | `/rsstu/users/r/rfguerre/solgenomes/laics/dros/dgrp_pubdata/dgn3r_payne` | 14 GB, durable copy. Scripts and handoffs may still say `/share/guerrerolab/baturne5/dgrp_pubdata`, which is the old scratch location |
| Deer mouse pipeline outputs (BAMs, joint VCFs, popgen windows) | `/rsstu/users/r/rfguerre/solgenomes/baturne5/deer_mouse/deer_mouse_gulf_islands/analysis` | durable copy (~3.5 TB). The pipeline's working root is still `/share/guerrerolab/baturne5/deer_mouse_gulf_islands` (scratch, ~10 TB) |
| Dros LAICS 10k-replicate tree run | `/share/guerrerolab/baturne5/laics_output/real/parameters_dros_20261130_123603_747732` | **2.6 TB, on purgeable scratch.** Don't duplicate, merge or delete without explicit approval; keep compact summaries for future screens instead of trees |

## Simulator changes and reintegration
`guerreror/laics` (`main`, `smc-integration`) is the non-agent version; this workspace
never pushes to it. Simulator edits are committed here, and a human moves them upstream later.
- Keep commits that touch `simulator/` **separate** from empirical commits, with clear
  messages: each one becomes a patch for upstream.
- Don't reformat or mass-rename simulator files; keep diffs minimal so patches apply cleanly.
- Reintegration (done by a human):
  ```bash
  # in this workspace: one patch per commit touching simulator/, paths made relative
  git format-patch --relative=simulator -o /tmp/laics-patches <import-commit>..main -- simulator/
  # in a guerreror/laics clone
  git checkout -b claude c87f08c && git am /tmp/laics-patches/*.patch
  # then push `claude` and open a PR into main / smc-integration
  ```
  `<import-commit>` = the workspace commit "Import LAICS simulator ... @ c87f08c".

## Storage rules (NCSU Hazel), important
| Location | Use | Notes |
|---|---|---|
| this workspace | code, configs, small metadata | no data, no logs, no outputs |
| `/rsstu/users/r/rfguerre/solgenomes/laics/{sims,dros,mosquito,mouse}` | shared inputs + final results | durable, group `oit-rsrch-rfguerre-solgenomes`, ~10 TB total shared by the whole lab: check `df -h` before big writes |
| `/share/guerrerolab/<user>/` | job scratch only | **purged after 30 days**; copy anything worth keeping to solgenomes |

- Before writing to solgenomes run `umask 002` so the other person can edit the files.
- Never delete or overwrite files in another person's area without asking them.

## Known issue: hardcoded personal paths
Many empirical scripts still hardcode `/usr/local/usrapps/guerrerolab/baturne5/...` and
`/share/guerrerolab/baturne5/...` (outputs, conda envs such as `envs/ag1k-allel`,
`envs/ag3-dadi`, `malariagen/bin`). These won't work under another account and the
`/share` ones are purgeable. When touching a script, move paths into a config/variable
pointing at `solgenomes/laics/...` and the `envs/*.yaml` spec, rather than adding new
hardcoded paths.

## Working together
- One branch per task; open a PR. Don't commit directly to `main`.
- Pull before starting a session; push at the end.
- Record decisions (locked study designs, sample choices, QC thresholds) in the
  relevant system README so both Claude sessions see them.
- SLURM logs (`*.out`) go to scratch or solgenomes, not the repo.
