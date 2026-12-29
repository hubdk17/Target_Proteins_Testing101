# Methodology

How a target becomes a ranked set of binder candidates in this project, and what is
checked at every step. The companion documents are
[RESULTS.md](RESULTS.md), [EVALUATION-AUDIT.md](EVALUATION-AUDIT.md) and
[LIMITATIONS.md](LIMITATIONS.md).

---

## 1. Third-party models driven by this pipeline

| Role | Model | Licence |
|---|---|---|
| Backbone generation | RFdiffusion | BSD |
| Backbone generation (alternative) | BoltzGen | MIT |
| Sequence design | ProteinMPNN | MIT |
| Complex scoring | AlphaFold2, initial-guess variant from `dl_binder_design` | Apache 2.0, weights CC BY 4.0 |
| Structure prediction from sequence | AlphaFold2 via a local ColabFold install | Apache 2.0 |
| Interface energy | PyRosetta, REF15 score function | academic licence |
| Molecular dynamics | AMBER, ff14SB | academic licence |

None of these is redistributed in this repository. The scripts here prepare their
inputs, submit them, and read their outputs with the gates and controls described below.

## 2. Stage 0 — target preparation

A target structure is never used as downloaded.

1. **Entry and chain selection is made by reading the structure, not by contact count.**
   On one target, letting contact count choose the partner chain selected a pro-domain
   rather than the functional groove; on another, the chain that gives the binding groove
   is not the chain the entry is named for. The chain is chosen deliberately and recorded.
2. **Residue numbering is derived, never read from a header.** Numbering offsets are
   established by matching the first modelled residues against the deposited sequence
   record, and a chain whose sequence record is not one continuous segment is refused
   rather than fused — fusing one produced a chimera with an artificial junction whose
   downstream measurement had to be voided.
3. **Chain breaks are measured and written into the design specification**, so the
   generator is not asked to design against a gap it cannot see.
4. **Stereochemistry is checked per residue** (`44_chirality_check.py`). Structure-repair
   tools silently rebuild loops containing D-amino acids, and a D-residue is invisible to
   every downstream gate. Every prepared input is checked before use.

The checker itself was calibrated against known-good structures after an early version
reported every L-residue as D — the invariant-is-a-bug rule in the README comes from this.

## 3. Stage 1 — backbone generation

A binder backbone is generated against the fixed target, either as a whole-surface search
or aimed at specified hotspot residues.

- **Compactness must be enforced during generation, not selected afterwards.** Without a
  radius-of-gyration term, a large fraction of fixed-length designs come back as single
  straight helices. These then score well on naive contact counting and on predicted
  confidence, so they survive exactly the filters most likely to be applied to them.
- **The compactness term is site-dependent in its effect** and its influence must be
  verified per target rather than assumed from another run.
- **Hotspot conditioning aims the search** and demonstrably moves designs onto the
  intended site. What it supplies the model, however, is one bit per target residue with
  no chemical content; the quantitative effect of hotspot count is in
  [RESULTS.md](RESULTS.md).
- **Run configuration is read back from the resolved configuration file**, not from the
  submission script, because the submitted value and the value the model received have
  differed — an environment-variable list was silently truncated at its first element,
  producing an unintended one-hotspot arm.

## 4. Gate 1 — compactness

```
Rg / (2.2 · N^0.38) < 1.30
```

Normalising the radius of gyration by chain length makes the cut comparable across binder
lengths. This is a **gate, not a tiebreaker**: contact counting applied without it
preferentially selects the straight-helix failures.

## 5. Stage 2 — sequence design

Sequences are designed onto each surviving backbone. Multiple sequences per backbone are
required, because within-backbone variation in the final score is larger than most
between-backbone differences.

The sequence design stage reads the target's chemistry strongly: holding the seed and the
backbone fixed and changing a single target residue changes almost every designed
sequence. This is the clearest evidence in the project that target chemistry does enter
the pipeline — but it enters at the sequence stage, after the backbone geometry has
already been committed.

## 6. Gate 2 — self-consistency (fold-back)

Each designed sequence is folded **alone**, without the target, and the result is
superposed on the backbone it was designed for.

```
Cα RMSD (sequence folded alone vs its designed backbone) < 2 Å
```

This asks whether the sequence actually encodes the shape it was written for. It is a
**floor**: passing says the design is not self-contradictory, and nothing more. It
carries no information about the later interface score, so every survivor is scored.

## 7. Stage 3 — complex scoring, and Gate 3

Surviving sequences are assembled into complexes with the target
(`43_build_complex.py`) and scored with the initial-guess structure predictor.

```
pae_interaction < 10
```

Assembly carries hard asserts, because the scoring code fails silently in several ways:
it requires the binder as the first chain, it breaks when residue numbers collide across
chains, and its output renumbers from 1 and loses the input chain labels — so any
downstream footprint or distance measurement keyed on the input numbering silently
returns zero.

The threshold is used as published and is **not recalibrated** here, because its
calibration comes from a large set of experimentally tested designs that this project
does not have. Its reliability as a line is the subject of
[EVALUATION-AUDIT.md](EVALUATION-AUDIT.md).

## 8. Controls

A gate measures predictability. These measure something else, and a candidate is not
called a candidate until it has passed them.

### Scrambled-sequence decoy control

The binder's sequence is shuffled while the backbone and the docked pose are kept exactly
as designed, and the decoys are scored in the same batch, on the same hardware, as the
design. If the design's score is a property of its *sequence*, it beats its own decoys by
a wide margin; if it is a property of the shape and the pose, it does not. **This is the
project's test of specificity, and no other metric replaced it.**

### Independent interface energy

A physics-based interface energy is computed on the relaxed complex. Its replicate noise
is several kcal/mol, so it is read as **sign and rank, never as a magnitude**, and it is
used as a secondary check rather than a selection criterion. The relaxation is performed
once and then cloned across every arm of a comparison, so that arms differ only by the
variable under test.

### Footprint and epitope measurement

Which target residues the binder actually contacts is measured directly, from the nearest
binder atom to the nearest heavy atom of the target side chain — not by Cα-to-Cα distance,
which an earlier version of the ranking script used and which produced a false "misses the
hotspots" verdict. Footprints are additionally checked against known glycosylation sites
and, where relevant, against the surface the target uses for its own self-association.

### Mutation arms

To test whether a design pool genuinely depends on the residue it was aimed at, the pool
is re-scored against the target with that residue mutated, alongside a distant-residue
mutation as a negative control, in the same batch. A design pool that depends on the site
worsens on the hotspot arm and not on the distant arm.

### Paralog counter-screen

Where the target has close human paralogs, binders are re-scored against those paralogs
with the receptor superposed into the same frame. Affinity to one member of a family says
nothing about discrimination within it, and for closely related families this, not
affinity, is the hard problem.

## 9. Statistical discipline

- **Equal n per cell.** A comparison between arms is read only when the arms have equal
  numbers of designs; an incomplete arm is reported as incomplete.
- **Resolution is stated.** At fifty designs per cell, a pass-rate comparison resolves
  roughly three tiers and no finer; differences inside a tier are not interpreted.
- **Pooled and per-target figures are kept separate.** A pooled effect across targets is
  not quoted as a prediction for any single target, because the per-target spread in this
  project runs from zero to twenty-eight points on the same comparison.
- **The replicate band qualifies every score.** A single design requires roughly three
  units of difference to be resolvable, and any score within about one unit of a gate is
  not a verdict without replicates.
- **Predictions are recorded before measurement** and scored afterwards, including the
  ones that were wrong; several are documented as wrong in these notes.

## 10. Molecular dynamics

Where dynamics is used, it tests whether a designed complex stays assembled, not how
tightly it binds — a trajectory of this length cannot deliver an affinity. Any system
built with a structure-repair step is chirality-checked after the build, since the build
itself can introduce D-residues.
