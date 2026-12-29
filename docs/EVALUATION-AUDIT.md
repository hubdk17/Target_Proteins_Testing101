# Audit of the Evaluation Layer

The central methodological contribution of this project. Every figure below was measured
in this work; the caveats are stated with the numbers rather than after them.

---

## 0. The root cause

The standard de novo binder pipeline runs three learned models in sequence — backbone
generation, sequence design, complex scoring — and triages the output on the structure
predictor's interface confidence, `pae_interaction`, against a published pass line of 10.

**None of the three computes a binding energy.** There is no electrostatics term, no
desolvation term and no entropy term anywhere in the loop. The gate reports how confident
the predictor is that it can draw those two chains in that arrangement. Reading it as
evidence of binding substitutes *structural predictability* for *molecular affinity*.
Every fault below is a consequence of that substitution.

---

## 1. The gate is noisiest exactly where it decides

Measured across **997 scored complexes drawn from 39 score tables** — every complex scored
in the project — analysed from the tables alone.

### The cache illusion comes first

Of **176** design names appearing in more than one table, **66 are bit-identical**,
because the scoring script silently skips any output file already present in the
destination folder. Counting those as replicates makes the metric look far more stable
than it is. Only the **110 genuine re-predictions** measure anything.

### The noise is heavy-tailed, not Gaussian

Over those 110 repeats: median shift **0.18** units, mean **0.57**, **maximum 5.49**, with
**4 of 110** moving more than 3 units. The metric is not deterministic across devices,
across nodes, or on one node with identical inputs.

### The honest flip rate is conditional

The overall verdict-flip rate, 3 of 110, is misleading, because a design scoring 26 can
never cross a line at 10. Restricted to the **22 repeats whose mean lies within 3 units
of the gate**, **3 flip pass/fail — about 1 in 7 (14%)**. That is the decision-relevant
figure and the one quoted here.

### Why it behaves this way

`pae_interaction` saturates near the predictor's error ceiling. Off-site designs are
pinned against that ceiling and look rock-steady, while docked designs in the 9–20 band
move most. The consequence is a **usable coarse gate and a poor ranker, worst precisely
in the band where it is being asked to decide**. A score far below the line is
informative; a score within about a unit of it is not a verdict without replicates.

### Caveat stated every time

**106 of the 110 genuine replicates come from a single target.** Transferring this noise
band to a new target is an explicit assumption, not a measurement, until replicates exist
on that target.

---

## 2. No cheaper confidence metric can pre-screen or rank

The obvious economy is to filter on something cheap before paying for complex scoring.
Over the full 997-complex corpus, that economy does not exist.

- The best correlate of the gate among the predictor's own columns is the target
  displacement RMSD at **ρ = 0.68** — which **collapses to ρ = 0.32 among passers**. High
  displacement only flags designs the predictor threw off the binding site, which is the
  same event as saturation. Every other confidence column is weak in both views.
- **Confidence does not rank fold quality either** (r = −0.162 against fold-back RMSD),
  and simple wrong folds score highest: straight-rod designs returned the best predicted
  confidence in the pool while correct folds sat well below them.
- **Self-consistency is a floor, not a ranker.** On one backbone, every sequence passing
  the fold-back check spanned roughly 6 to 26 in interface score; within-backbone spread
  runs 11–20 units. Single-sequence screening of a backbone therefore does not work, and
  every gate-2 survivor must be scored.

**There is no pre-scoring shortcut hiding in the confidence columns.** The expensive gate
must be run, and the decoy control remains the discriminator.

---

## 3. Each popular alternative metric fails on its own

Every one of these was tested in this project and rejected or demoted on measurement.

| Metric | How it failed |
|---|---|
| Co-folding interface confidence (ipTM) | A known wild-type binder scored *worse* than a random 40-residue string. Rejected outright as a filter. |
| Heavy-atom contact counting | On a target with an experimentally known hotspot hierarchy, it tied the dominant hotspot with a secondary one and ranked a non-hotspot above a real one. |
| Interface gap volume | Its largest signals were rim and control residues, and it moved in the wrong direction for the real hotspots. |
| Physics-based interface energy | Replicate noise of several kcal/mol, and on one target it could not rank a gate-passing design above a gate-failing one — a large packable interface relaxes well regardless. Demoted to a secondary check: sign and rank only. |
| Hotspot burial fraction | Across 25 designs, burial of the target's dominant hotspot ring spanned 56–98% with **zero correlation** to the gate (ρ = −0.003); the design burying it most scored worst. |

A two-second CPU calculation of **buried apolar surface area** did recover the
experimental hotspot order on the benchmark target where contact counting failed, and is
retained as a cheap deterministic check — but as a check on the interface, not as a
substitute for the gate.

---

## 4. Blind spots in the generators themselves

- **Straight-rod collapse.** Without a compactness term during generation and an explicit
  gate afterwards, a large majority of fixed-length designs return as single straight
  helices, which then game both contact counting and predicted confidence.
- **A label-versus-geometry shortcut at the backbone stage.** Deleting a hotspot's
  physical side-chain atoms while keeping its residue label changed nothing in the
  generated output; flipping the residue label alone produced the entire effect. The
  model was responding to one-hot residue identity, not to three-dimensional geometry.
  **This is target-specific and is reported as such**: one further target replicated it,
  another went the opposite way with geometry load-bearing, and two more were
  underpowered. It is also not a statement about the whole pipeline — downstream, the
  designs are genuinely dependent on that residue, by both the gate and an independent
  energy.
- **A low pass rate hides more than one cause.** Across six targets at fifty designs per
  cell, raising the hotspot count from one to five lifted the compactness pass rate from
  **18.3% to 31.3% pooled** (z = +3.69, p ≈ 2 × 10⁻⁴). Per target, the same comparison
  ranges from **zero** points where the site already worked, to **+28** where the run had
  been mis-aimed, to a target that stayed on the floor regardless because its recognition
  chemistry is not something a de novo binder can present. One floor number concealed
  three different conditions.
- **Flat interfaces resist free-backbone design.** Generation succeeds on pockets and
  featured epitopes; three independent strategies failed against one genuinely flat,
  extended interface.
- **Specificity and stability lie outside the objective entirely.** Scoring affinity to
  one target says nothing about paralogs that are ~88% identical in the relevant domain.
  And the structure predictor is blind to a known destabilising point mutation: the mutant
  model sits 0.70 Å from wild type, confidence is unchanged and the cavity the mutation is
  famous for never opens. It predicts alignment-driven structure, not thermodynamics.

---

## 5. The software fails silently

A practical finding of equal weight: in this stack, failures mostly do not raise errors.
Each guard below exists because the failure happened first.

| Silent failure | What it did | Guard now in place |
|---|---|---|
| Output cache reuse | Produced 66 of 176 bit-identical "replicates" | Fresh output directories; identical numbers are read as a cache hit, never as agreement |
| Output renumbering | Scored structures renumber from 1 and lose chain labels, so footprint and distance checks silently return zero | Key every measurement by chain position, never by input residue id |
| Chain order and fixed-width columns | Scoring fails silently unless the binder is the first chain; column shifts corrupt atom names | Hard asserts at complex-build time |
| Atom-name matching in the structure loader | Atoms are matched by name against the residue label's canonical set and unmatched atoms are masked, so one control condition is not constructible at all | Documented as a limitation; the experiment was redesigned around it |
| Stereochemistry | The first L/D checker reported every residue of a known-good structure as D | Calibrated against known-good inputs; invariants treated as bugs |
| Scheduler status | Jobs reported failure on success, and success with most of their arms dead | A run is judged by output file count and elapsed rate, never by a status code |
| Configuration truncation | An environment-variable list was truncated at its first element, silently changing the experiment | Configuration is read back from the resolved config, not the submission script |
| Column reading by position | Score tables are appended to, so positional reads drift | Columns are read by name, into a fresh table per run |

---

## 6. What the audit changes about practice

1. **Gate, do not rank.** Use the interface metric as a pass/fail line, not as an
   ordering, and never rank on predicted confidence.
2. **Calibrate the replicate band before quoting any score near the line**, and re-score
   a handful of old inputs in every batch — this is free and it measures the current
   noise floor.
3. **Make the scrambled-sequence decoy control, not the gate, the test of specificity.**
4. **Run the free deterministic checks first** — compactness, stereochemistry, buried
   apolar surface, footprint, glycan and paralog alignment — since they cost seconds and
   have known noise floors.
5. **Map where each claim stops holding**, across targets and across generators, and
   publish the boundary rather than the headline.

> De novo design pipelines do not measure binding energy, and their decisive metric flips
> roughly one verdict in seven near its own threshold. Reliable triage therefore requires
> strict pass/fail gating, calibrated replicate noise, scrambled-sequence decoy controls,
> and explicit boundary mapping across targets and generators.
