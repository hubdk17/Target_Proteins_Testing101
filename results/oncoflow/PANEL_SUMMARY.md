# OncoFlow binder panel - results as of 2026-12-21

Pipeline for every row: BoltzGen whole-surface generation (design -> BoltzIF inverse folding
-> Boltz-2 folding) -> AF2 initial-guess gate 3. **The gate is `pae_interaction < ~10`**, a
published calibration against ~1000 lab-tested designs; it saturates near 31.75, so a pool
pinned at 25-28 means AF2 rejects every interface rather than ranking them.
Score files for all of this are in `scores/`, structures in `<set>/*.tar.gz`.

| target | residues, fold | designs | passers | best `pae_interaction` |
|---|---|---|---|---|
| CEACAM5 N-domain | 111, single Ig | 20 | **1** | **9.09** (`cea5n_00`) |
| CEACAM5 A3-B3 | 177, two Ig on a hinge | 60 | 0 | 25.93 |
| CEACAM5 A3 alone | 92, single Ig | 60 | 0 | 24.96 |
| **EGFR domain III** | 171, L2 leucine-rich | 60 | **1** | **5.12** (`egfrd3_05`) |
| CEACAM6 N-domain | 108, single Ig | 60 | gate not yet run | - |

## EGFR domain III - the best result in the programme
`egfrd3_05`: `pae_interaction` **5.118**, fold-back `binder_aligned_rmsd` 0.50,
`plddt_binder` 93.1, `target_aligned_rmsd` 0.96, 85-residue binder
`GARCAGAARRAVELVEWAAKRTTDKEAIKIAVALAADYLRRVCPDCPAAQAAVAACEEAIEKEDDAEAIVARSLAALTAAAAACA`.
Next best `egfrd3_20` at 11.13, then 14.18 / 15.83 / 18.33.
- 5.12 sits about 5 units below the gate, well outside the measured AF2 noise band
  (~0.5 typical, 2-4 in the tail). The CEACAM5 N-domain passer at 9.09 sat within 1 unit of
  the gate and needed a replicate before it could be called; this one does not.
- **Its epitope is the cetuximab epitope.** Footprint = 25 residues of domain III; the
  cetuximab epitope computed from 1YY9 itself (EGFR chain A within 4.5 A of the Fab chains
  C/D) is 22 residues; **15 are shared**, 60% of the footprint, Jaccard 0.47.
- The same is true of the whole pool: 22 of 60 designs never docked, and of the 7 with a
  real footprint (>=10 residues) a mean **77%** of contacts lie on that epitope. The
  unaimed search converges on the one surface of domain III that a validated therapeutic
  antibody also binds.
- Zero overlap with the N-glycosylation sequons (UNP 328, 337, 389, 420).
- Caveat stated plainly: the receptor is 1YY9 chain A, i.e. the cetuximab-BOUND
  conformation, so that surface is presented here in an antibody-complementary state. The
  convergence is evidence of designability, not independent of the structure's provenance.
- EGFR is the de-risked positive control of the panel, not a tumour-specific target.

## Correction: the A3 "replicate" measures nothing
`cp_cea5a3_cea5a3_1218_1944.sc` and `..._1220_1500.sc` are **bit-identical across all 60
designs** (mean and max |delta| = 0.000). The second job re-scored the cached predictions in
`cplx_out/cea5a3` instead of predicting again, the same artefact that hit the first MyBP-C
decoy control. So there is **no noise measurement on this target**; the noise band quoted
anywhere in this workstream is still the IL-6 one. A real replicate needs a FRESH output
directory, not a repeat submission.

## What still needs a GPU
1. Decoy control on `egfrd3_05` (scrambled and random binder sequence on the same backbone
   and pose) - the only test that the interface is sequence-specific rather than merely
   foldable. Until it passes, `egfrd3_05` is a candidate, not a result.
2. CEACAM6 N-domain gate 3 (`inputs/cea6n.tsv`, designs already generated and converted).
3. Paralog counter-screen for `egfrd3_05` if the decoy control passes (ERBB2/3/4 domain III).

## Statistics, so the table is not over-read
Every "success" here is a single design. 1/20 vs 0/60 is Fisher p = 0.25; pooled, the
CEACAM5 A3/B3 region (0/120) is worse than the successful targets (p = 0.036) but no single
pair of rows is distinguishable. At a true 5% rate, P(0 of 60) = 4.6%. What makes
`egfrd3_05` notable is its MARGIN below the gate, not the 1/60 rate.
