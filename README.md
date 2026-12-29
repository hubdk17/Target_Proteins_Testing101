# De Novo Protein Engineering — Binder Design and Evaluation Audit

A research codebase for **de novo protein binder design**: generating a small protein
that binds a chosen site on a chosen target protein, and — equally — measuring how far
the computational evidence for binding can actually be trusted.

The pipeline is a three-stage generative stack (backbone generation → sequence design →
structure-based complex scoring) wrapped in a set of pass/fail gates, negative controls
and reproducibility checks written for this project. A substantial part of the work is
the **audit of the evaluation itself**: the scoring metric that the field treats as a
verdict is, as measured here, a usable coarse filter and a poor ranker, and it is least
reproducible precisely in the score band where it decides.

---

## Contents

| Document | What it covers |
|---|---|
| [docs/METHODS.md](docs/METHODS.md) | The pipeline, every gate, the controls, and how structures are prepared and verified |
| [docs/RESULTS.md](docs/RESULTS.md) | Outcomes by target: design pools, validated candidates, and the negative results |
| [docs/EVALUATION-AUDIT.md](docs/EVALUATION-AUDIT.md) | The measured failure modes of the scoring stack — the central methodological contribution |
| [docs/LIMITATIONS.md](docs/LIMITATIONS.md) | What this work does not establish, stated explicitly |
| [docs/RESULTS-m1.md](docs/RESULTS-m1.md) | Run log for the multi-target `m1` arm groups |
| [docs/README.md](docs/README.md) | Index of documents, with their status |

---

## Problem statement

Designing a protein that binds a specified surface of a specified target is a central
problem in molecular engineering, with applications in therapeutics, diagnostics and
biosensing. Generative models have made the *generation* step cheap: thousands of
candidate binder structures and sequences can be produced for a new target in hours.

The bottleneck has moved to **selection**. Wet-lab validation is slow and expensive, so
candidates are triaged computationally. The standard triage metric is the predicted
aligned error at the interface (`pae_interaction`) reported by a structure predictor run
on the designed complex, with a published threshold used as a pass/fail line.

That metric is a confidence estimate, not an energy. **No stage of the standard pipeline
computes an interaction energy** — there is no electrostatics term, no desolvation term,
no entropy term anywhere in the loop. A design that passes has been judged *predictable*,
not shown to *bind*. This repository documents what that substitution costs, quantifies
it, and implements the controls that recover part of the lost discriminative power.

## Objective

1. Build a reproducible end-to-end binder design pipeline that can be pointed at a new
   target protein and run to a ranked set of candidates.
2. Characterise the pipeline's evaluation layer: measure its replicate noise, find where
   its verdicts flip, and test whether any cheaper metric can stand in for it.
3. Add controls that test specificity rather than predictability, and apply them.
4. Report negative results and boundary conditions with the same weight as successes.

---

## The pipeline

```
Stage 0   Target preparation        cleaning, numbering, chain selection, chirality check
Stage 1   Backbone generation       binder backbone generated against the fixed target
GATE 1    Compactness               Rg / (2.2 · N^0.38) < 1.30
Stage 2   Sequence design           sequences threaded onto the surviving backbones
GATE 2    Self-consistency          Cα RMSD of the sequence folded alone vs its backbone < 2 Å
Stage 3   Complex scoring           predicted complex, interface confidence
GATE 3    Interface confidence      pae_interaction < 10
CONTROL   Scrambled-sequence decoy  same backbone and pose, shuffled sequence — must fail
CONTROL   Interface energy          independent physics-based check, read as sign and rank
CONTROL   Footprint / epitope       which target residues the binder actually contacts
```

**Gates discard; rankings only sort what survived.** A design must clear every gate
before any ranking is applied to it. Ranking before gating carried a broken design a long
way into this project before it was caught, and the ordering above is a direct
consequence.

Two rules that follow from measurement rather than preference:

- **Never rank designs by predicted confidence (pLDDT).** Sequences that collapsed into
  straight rods returned the *highest* confidence in the pool while correct folds sat
  well below them: a simple wrong structure is easy to predict. Only RMSD against the
  designed backbone can select a sequence.
- **Self-consistency is a floor, not a ranker.** On a single backbone, every sequence
  passing the fold-back check spanned roughly 6 to 26 in interface score. Every survivor
  must be scored; none can be screened out early on this basis.

Full detail, including the preparation steps and the verification checks, is in
[docs/METHODS.md](docs/METHODS.md).

---

## Repository layout

```
02_prep_targets.py              Stage 0 — target cleaning, numbering and contig derivation
31_rfd_multi.sbatch             Stage 1 — backbone generation, array over targets
32_gate1_compactness.sh         Gate 1 — radius-of-gyration ratio
33_mpnn_multi.sbatch            Stage 2 — sequence design
thread_multi.py                 Gate 2 — fold-back input preparation and bookkeeping
40_gate2_selfconsistency.sbatch Gate 2 — fold the designed sequence alone
41_gate2_report.sh              Gate 2 — report
42_grip_rank.py                 Hotspot engagement / coverage measurement
43_build_complex.py             Stage 3 — complex assembly with chain-order asserts
44_chirality_check.py           Gate 0 — per-residue L/D stereochemistry check
50_build_mutation_arms.py       Mutation-arm construction for the control experiments
52_mutation_report.py           Mutation-arm readout
docs/                           Methodology, results, audit and limitations
```

Scripts are numbered in execution order. Each is self-contained and prints what it is
about to do before it does it; several carry hard asserts that stop the run rather than
emit a silently corrupted file.

## Running the pipeline

The scripts are written for a Slurm-managed Linux cluster and expect to sit alongside
clones of the generative models they drive and their respective Python environments.
They are run one stage at a time, with the output of each stage read before the next is
submitted.

```
python3 02_prep_targets.py                    # read the output before submitting anything
sbatch --array=1 31_rfd_multi.sbatch
bash 32_gate1_compactness.sh
sbatch --array=1 33_mpnn_multi.sbatch
python3 thread_multi.py
sbatch --array=1 40_gate2_selfconsistency.sbatch
bash 41_gate2_report.sh
python3 42_grip_rank.py
python3 43_build_complex.py
```

Stage 3 scoring and the decoy controls are run from the same working directory against
the complexes written by `43_build_complex.py`.

## Engineering practices adopted

The audit produced a set of practices that are now applied to every run, because each
one was adopted after a silent failure rather than in anticipation of it:

- Write the prediction down **before** measuring.
- Treat any value that is invariant across independent samples as a bug until proven
  otherwise.
- Verify what *arrived*, not what was sent — judge a run by its output files and
  elapsed rate, never by a scheduler status code.
- Keep the negative control in the same batch as the measurement it qualifies.
- Report an underpowered comparison as underpowered rather than as a null result.
- Never generalise from one site, one sample or one backbone.

## Status

The pipeline runs end to end and has been applied to multiple target classes. Results,
including the candidates that cleared every gate and control and the campaigns that
failed, are in [docs/RESULTS.md](docs/RESULTS.md). Open work and the explicit boundaries
of each claim are in [docs/LIMITATIONS.md](docs/LIMITATIONS.md).

## Attribution of third-party tools

This repository contains only the pipeline, gates, controls and analysis written for
this project. The generative and predictive models it drives are third-party research
software, used under their own licences and cited in
[docs/METHODS.md](docs/METHODS.md); none of their code or weights is redistributed here.
