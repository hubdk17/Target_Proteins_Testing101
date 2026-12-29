# Results

Outcomes by workstream. Figures are given with the caveats that qualify them; negative
results are included with the same weight as successes. The noise band that qualifies
every interface score is in [EVALUATION-AUDIT.md](EVALUATION-AUDIT.md), and the explicit
boundaries of each claim are in [LIMITATIONS.md](LIMITATIONS.md).

Candidate-level detail — sequences, per-design scores and epitope analyses for the active
campaigns — is held outside this repository while that work is unpublished. What is
reported here is the methodology, the pass statistics and the findings.

---

## 1. The pipeline runs end to end

The stack has been run to completion on targets spanning cytokines, receptor ectodomains,
intracellular regulators, enzymes and immunoglobulin domains, including several hundred
generated backbones, several thousand designed sequences and **997 scored complexes**
across 39 scoring runs. The gates, controls and asserts described in
[METHODS.md](METHODS.md) are applied to all of them.

## 2. Design pools, not lucky hits

On the project's reference target, a full sweep of every gate-2 survivor — **319
complexes over 47 backbones** — returned **16 designs below the interface gate (5.0%),
spread across 7 different backbones**, with the best four on different backbones. The
distribution across backbones is the point: the outcome is a design pool rather than a
single fortunate sample.

Two designs in that passing set came from backbones that had not appeared in an earlier
top ten, and one of them had scored 23 on its single previously sampled sequence —
direct evidence for the rule that no backbone can be screened on one sequence.

## 3. Candidates that cleared every gate and control

Across the programme, a small number of designs have passed the interface gate **and**
the scrambled-sequence decoy control **and** an independent interface energy check:

- **Two decoy-validated binders against immunoglobulin domains** of an assigned
  muscle-protein target, on two distinct domains, at interface scores of 8.84 and 7.82
  with independently computed interface energies of −39.7 and −56.8. Both beat their own
  scrambled decoys by a wide margin, which is what makes them sequence-specific rather
  than shape-specific.
- **A lead candidate against a receptor ectodomain domain**, from an unaimed
  whole-surface search, at an interface score of **5.12** — five units below the gate and
  far outside the replicate band, with a fold-back RMSD of 0.50 and high predicted
  confidence on both chains. Its decoy control has not yet been run, so it is reported
  here as a **candidate, not a validated binder**.
- **A borderline candidate against a tumour-antigen domain** at 9.09, which sits within
  about one unit of the gate and is therefore explicitly **not callable** without
  replicate scoring. It is recorded as borderline rather than promoted.

A methodological note from the immunoglobulin work: interface energy alone could not rank
the validated design above a gate-failing one, because a large packable interface relaxes
well whether or not the sequence is right. The interface confidence plus the decoy
control was the discriminator.

## 4. Hotspot conditioning — the cleanest statistics in the project

Six targets, same scripts, same contigs, same compactness term, **fifty designs in every
cell**, both arms read back from the resolved configuration.

| Hotspots supplied | Compactness pass rate, pooled over six targets |
|---|---|
| 1 | 55 / 300 = **18.3%** |
| 5 | 94 / 300 = **31.3%** |

z = +3.69, p ≈ 2 × 10⁻⁴.

**The pooled figure must not be quoted as per-target guidance.** Per target the same
comparison gives zero points on a target already performing well, +6 and +12 on two
others, **+28 and +24** on two that had been mis-aimed, and **+8 from a floor of zero** on
a target that stayed on the floor. The reading: additional hotspot bits **rescue a
mis-aimed run, do nothing for a site that already works, and cannot fix an intrinsically
hard surface.** The single low pass rate that preceded this experiment had been
concealing all three conditions.

This experiment also overturned two of the project's own earlier conclusions, both
recorded in the repository history, and a prediction written down in advance was wrong by
more than two tiers.

## 5. Generator comparison on a positive control

Two backbone generators were compared on a benchmark target with a single dominant
pocket, both judged on **this project's gate** rather than on either tool's own ranker,
and both landing on the correct pocket in every passing case. The alternative generator
matched or exceeded the established one whether or not it was told where to bind, and
aiming it made no difference on this target because the pocket is the target's only
dominant site.

Caveats kept visible: the benchmark structure is in the established generator's training
set, so this is a unit test rather than evidence about novel targets; the sample sizes
are small; and the aiming result is a statement about a single-pocket target that should
not be generalised.

## 6. Structure-prediction validation, and a blind spot

Folding a well-studied tumour suppressor's domains against solved structures:

- The DNA-binding domain reproduces its crystal structure at **0.54 Å** core RMSD.
- The two disordered terminal regions are correctly predicted as disordered.
- The oligomerisation domain is weak as a monomer but, predicted as a tetramer, assembles
  credibly and matches the solved tetramer at **1.99 Å** over the ordered core — the
  protomer fold *and* the quaternary packing are recovered.
- **A known destabilising point mutation is invisible to the predictor**: 0.70 Å from
  wild type, unchanged confidence, and the cavity that the mutation is characterised by
  never opens.

Caveat: this domain is heavily represented in the structural database, so the agreement
is strong-baseline reproduction rather than an out-of-distribution test. The informative
part is the blind spot, not the RMSD — the predictor returns alignment-driven structure,
not thermodynamic stability, and a design pipeline built on it inherits that.

## 7. Negative results, kept

- **A flat extended interface defeated three independent design strategies** — a small
  aimed campaign, a whole-surface search and a larger aimed campaign — with the best
  interface score reaching only 22 and the binder footprints collapsing. Free-backbone de
  novo design against flat, extended interfaces is not reachable with this stack; it would
  need scaffolded or helically constrained binders. Closed and written up as a negative
  result.
- **One target stayed on the compactness floor across every condition tried**, because
  the recognition chemistry it requires is not something a de novo binder can present.
  Recorded as a target problem rather than a pipeline problem.
- **A co-folding confidence gate was tested and rejected** after a known wild-type binder
  scored worse than a random sequence.
- **A distance-based pattern across targets was retracted** after it was traced to an
  artefact rather than a mechanism.
- **A proposed auxiliary training objective for the in-house generator made results
  worse** and was turned off by default, against a prediction recorded in advance that it
  would help.

## 8. In-house backbone generator

An independent flow-matching backbone generator was built as a replacement for the
generation stage, to test how much of the pipeline's behaviour is intrinsic to the
architecture rather than to the task.

Backbone connectivity error improved across three model generations (bond-length error
19.7 → 7.4 → **5.9**, with a tenfold reduction in steric clashes and a realistic chain
extent). Two clean negatives then bounded the problem: a **fifteen-fold larger training
corpus** (18,675 chains, 2.3 M frames) left both the training loss and the secondary
structure content essentially flat, and **extra model capacity did not help either**.
With data and size both excluded, the remaining gap is architectural or an objective
problem. All models still produce roughly 75% loop content, so secondary structure
remains the frontier.

Structural coherence is treated here as a **ladder** — connectivity, then clash-freedom,
then real secondary structure, then compactness, then designability — and connectivity,
the thing that improved, is necessary and far from sufficient.

## 9. Benchmark and corpus artefacts produced

- A **997-complex scoring corpus** assembled from every scoring run in the project, with
  its replicate structure resolved into cached and genuine repeats — the basis of the
  noise measurement in the audit.
- A **multi-protein benchmark set** built from solved structures, with derived numbering
  offsets, type-matching checks across alternative states, and a deliberate leakage
  control.
- A **training corpus** of 18,675 single chains with 2.3 M extracted frames, with its
  redundancy measured rather than assumed.
