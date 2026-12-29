# Limitations and Open Work

Stated explicitly, because every claim in [RESULTS.md](RESULTS.md) has a boundary and the
boundary is part of the result.

---

## 1. What this work does not establish

- **No design in this project has been tested experimentally.** Every candidate reported
  is a computational candidate. The pipeline's output is a ranked shortlist for a wet lab,
  not evidence of binding.
- **No stage computes a binding affinity.** The interface gate is a confidence estimate
  and the interface energy is a relaxed-complex score with multi-kcal replicate noise.
  Neither is an affinity, and they are not reported as one.
- **A negative interface energy does not mean binding**, and a passing gate score does not
  mean binding. Both are necessary-condition checks.
- **The decoy control establishes sequence-specificity, not affinity.** It shows that a
  design's score is a property of its sequence rather than of its shape and pose. That is
  the strongest computational claim available here.

## 2. Boundaries on specific findings

- **The replicate noise band is measured almost entirely on one target** — 106 of 110
  genuine replicates. Applying it to a new target is an assumption that must be stated
  until replicates exist on that target.
- **The label-versus-geometry finding is target-specific.** One further target replicated
  it, one went the opposite way with geometry load-bearing, and two were underpowered. It
  is not a statement about the pipeline as a whole, and the downstream designs are
  genuinely dependent on the residue in question.
- **The hotspot-count result is pooled over six targets** and ranges from zero to +28
  points per target. It is a real equal-n effect and it is not a per-target prediction.
- **The generator comparison is a unit test.** Its benchmark structure is in the
  established generator's training set, the sample sizes are small, and the aiming result
  concerns a single-pocket target.
- **The structure-prediction validation is strong-baseline reproduction**, not an
  out-of-distribution test; the informative part is the blind spot to a destabilising
  mutation, not the RMSD agreement.
- **One receptor campaign used a ligand-bound receptor conformation.** Any convergence of
  designs onto that surface is therefore not independent of the input structure's
  provenance, and the clean version of that test requires rebuilding the receptor from an
  unliganded entry.
- **An experiment that would complete one 2 × 2 control design is not constructible** with
  the current structure loader, which masks atoms that do not match the residue label's
  canonical set. The experiment was redesigned around the limitation rather than reported
  as if the missing cell existed.

## 3. Known gaps in the approach

- **Specificity is not in any objective.** Nothing in the loop penalises binding to a
  close paralog. For target families whose members are ~88% identical over the relevant
  domain, this and not affinity is the hard problem, and it is currently addressed only by
  a post-hoc counter-screen.
- **Stability is not in any objective either.** The structure predictor is demonstrably
  blind to a destabilising point mutation, so nothing in the pipeline assesses whether a
  designed protein will be stable or expressible.
- **Target chemistry enters too late.** The backbone generation stage receives target
  hotspot information as one bit per residue with no chemical content; chemistry enters
  only at the sequence stage, after the geometry has been committed. Target-conditioned
  interface features would be the capacity to add, and that requires a change to the model
  rather than to the surrounding pipeline.
- **No interaction energy steers any loop.** Energy is available only as a post-hoc
  filter, never as a signal that shapes generation.
- **Flat extended interfaces are out of reach** with free-backbone generation, as the
  closed negative result in [RESULTS.md](RESULTS.md) documents.

## 4. Open work

1. Run the outstanding decoy control on the leading receptor candidate, which is the only
   test of its sequence-specificity, and treat it as a candidate until that passes.
2. Complete the paralog counter-screen for the tumour-antigen family, where the paralogs
   are ~88% identical in the targeted domain.
3. Rebuild the receptor target from an unliganded entry and repeat the search, to
   separate designability from the provenance of the input conformation.
4. Replicate the interface-score noise band on a target other than the reference one, so
   the band stops being an assumption elsewhere.
5. Address secondary structure in the in-house generator, where data volume and model
   capacity have both been excluded as explanations.
6. Build a specificity objective into the loop rather than applying it afterwards.
