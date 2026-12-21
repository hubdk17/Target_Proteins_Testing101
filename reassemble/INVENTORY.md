# What exists, and where

Written 2026-12-21 so the work can be analysed without cluster or GPU access.
Everything listed as "in this repo" is on branch `claude/project-thread-5mn98g`
and needs nothing but a clone.

## Code (in this repo, `reassemble/`)

| file | what it does |
| --- | --- |
| `80_boundaries.py` | ordered blocks -> structural units via the error matrix; linkers; the orientation verdict |
| `81_assemble.py` | places a mobile domain around an anchor sub-assembly; per-junction scorecard |
| `82_reassemble.sbatch` | runs the above on a compute node |
| `83_compare_arrangement.py` | scores a model against a known arrangement, all chain assignments + a fit-free fingerprint |
| `84_reachability.py` | docks the anchor against a reference arrangement over 6 DOF |
| `85_steer.py` | steering experiment: fingerprint / crosslink / oracle arms, with the floor |
| `benchmark/86_build_benchmark.py` | builds the benchmark references and folding inputs |
| `benchmark/87_boundaries_all.sbatch` | boundary call across the whole benchmark |
| `benchmark/88_state_test.py` | which solved state did a fold pick |
| `benchmark/89_enumerate.py` | generates several plausible arrangements instead of one |

## Structures and predictions (in this repo)

- `benchmark/` - all six proteins: cleaned experimental references (nine PDB
  files, four of them second states) and the folding inputs.
- `reference/` - p53's 3KMD tetramer and c-Src's two states.
- `inputs/` - the two predicted p53 domains the layer assembles.
- `results/af_p53_full/`, `results/af_p53_core_dimer/`, `results/af_csrc_full/`,
  `results/af_bm_{adk,calmodulin,albumin,klenow}/` - every fold's scores JSON
  **and** model PDB. The scores JSON is what `80_boundaries.py` reads, so every
  boundary call can be reproduced on a laptop in seconds.
- `outputs/p53/` - the docked oligomerisation core (`reachability_pose.pdb`),
  the best and a median member of the 500-model ensemble, the ensemble summary,
  the per-junction scorecard, the full 500-model comparison against 3KMD, and
  the steering arms.
- `outputs/calmodulin_arrangements/` - the 50-member arrangement set, with its
  run log and numbers.
- `chimerax/` - the four scene scripts and the sheet explaining every colour.
  The structures those scripts open are the numbered copies delivered to
  `D:\Desktop\ChimeraX_Operate\p53_reassembly`.

## Deliberately NOT in this repo

- **The 500 p53 ensemble models in full** (284 MB). Two representatives and the
  complete score tables are here instead; `81_assemble.py` with
  `SEED`/`N_MODELS` reproduces the rest exactly, on a laptop, since the layer is
  deterministic for a fixed seed.
- **The void Abl run.** `af_runs/bm_abl` on the cluster folded a chimeric
  construct and its boundary call must not be cited. The corrected refold is
  `bm_abl2`.

## Still only on the cluster (push before losing access)

- `af_runs/bm_abl2/` - the corrected Abl fold's scores and model.
- `reassembly/benchmark/*_boundaries.txt` and `reassembly/p53/*` - text outputs
  of runs whose numbers are already written up in the two READMEs, so these are
  convenience copies rather than unique data.

Nothing needs a GPU to analyse. Everything that does need one has already been
run, and its scores and model are in `results/`.
