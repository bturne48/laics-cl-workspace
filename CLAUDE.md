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
  Example demographic models (e.g. `demes_dros_ooA.yaml`) live here.
- `empirical/`:
  - `dros/`       Drosophila In(2L)t, DGN Zambia (ZI) vs France (FR). See `dros/README.md`.
  - `mosquito/ag1000g_phase1/`  Anopheles 2La, Ag1000G phase 1 (Uganda etc.)
  - `mosquito/old/`             superseded scripts, kept for reference
  - `mouse/`      deer mouse (Gulf Islands) system
  - `paper/`      manuscript + figure scripts
  - `envs/`       conda environment YAMLs (export here; envs themselves are not portable)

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
