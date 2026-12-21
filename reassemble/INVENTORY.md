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

- **The 500 p53 ensemble models in full** (284 MB). The complete score tables
  and the best member are here instead, and `81_assemble.py` with
  `N_MODELS=500 MAX_TRIES=40000` rebuilds all 500 in 43 seconds on one core.
  NOTE, found while verifying this archive: the ensemble generated before
  2026-12-17 used the old all-atom clash rule and the current code does NOT
  reproduce it. Both runs are archived and labelled; see
  `outputs/p53/README.md`, which also records what the rule change bought
  (best member 24.76 -> 21.56 A).
- **The void Abl run.** `af_runs/bm_abl` on the cluster folded a chimeric
  construct and its boundary call must not be cited. The corrected refold is
  `bm_abl2`.

## Verified 2026-12-21 from a fresh clone

The repository was cloned from scratch and the whole chain re-run from it alone,
with no cluster and no GPU:

- all seven boundary calls (p53, c-Src, adk, calmodulin, albumin, klenow, Abl)
  reproduce the numbers quoted in this thread exactly;
- `88_state_test.py` reproduces adk at 1.87 A closed against 6.05 A open;
- `83_compare_arrangement.py` reproduces 24.76 and 32.72 A on the archived
  representatives;
- `89_enumerate.py` reproduces the regime (3.70 / 4.01 A at 2,000 draws, against
  3.55 / 3.21 A at 20,000);
- `81_assemble.py` rebuilds a 500-model ensemble in 43 s.

Nothing is cluster-only any more: `results/af_bm_abl2/` and
`results/reassembly_logs/` arrived in commit `54ef21a`.

Nothing needs a GPU to analyse. Everything that does need one has already been
run, and its scores and model are in `results/`.

## Added 2026-12-21, after the cluster run ended

- `results/score_tables/` — 39 AF2 initial-guess score tables, every gate-3 run
  the programme has done, 997 scored complexes. Pushed from the cluster in commit
  `6c8b03d`, so no measurement is cluster-only.
- `analysis/90_score_corpus.py` + `analysis/SCORE_CORPUS.md` +
  `analysis/score_corpus_report.txt` — those tables read together. The gate's own
  reproducibility measured on 110 genuine re-predictions (median move 0.18,
  worst 5.49, and 3 of the 22 repeats near the gate change verdict), the 66
  bit-identical repeats that are cache re-scores rather than replicates, and the
  finding that no cheaper column predicts the gate.
