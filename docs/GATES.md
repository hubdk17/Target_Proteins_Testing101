# The gates, as a pipeline spec

Written 2026-12-21 for building the software pipeline offline. One row per gate:
what it decides, what it needs to run, and what we have measured about it. Every
caveat here was measured on this project's own data, and several of them are the
reason a gate must not be used the obvious way.

## What runs where

| gate | script | needs | GPU |
| --- | --- | --- | --- |
| 1 compactness | `32_gate1_compactness.sh` | shell + awk | no |
| 2 self-consistency | `40_gate2_selfconsistency.sbatch`, `41_gate2_report.sh` | ProteinMPNN + AF2 | **yes** |
| 3 interface confidence | `45_gate3_complex.sbatch`, inputs via `43_build_complex.py` | the bundled AF2 initial-guess fork | **yes** |
| decoy control | `69_make_decoys.sbatch` then gate 3 | as gate 3 | **yes** |
| interface energy | `71_iface_score.py` | PyRosetta (academic licence) | no |
| grip / hotspot engagement | `42_grip_rank.py` | stdlib only | no |
| chirality | `44_chirality_check.py` | stdlib only | no |
| structural gate battery | `60_gate_battery.py`, `61_make_ala_scan.py` | stdlib only | no |
| binder footprint | `73_binder_footprint.sbatch` | gemmi | no |
| target hinge check | `78_hinge_check.py` | gemmi | no |
| paralog counter-screen | `77_paralog_swap.py` then gate 3 | gemmi, then as gate 3 | **yes** |

So six of these run today on a laptop with nothing installed, three need one pip
package, and the two that need a GPU are the two already measured as the
expensive and least reproducible ones.

## What each gate decides, and how it must be read

**Gate 1, compactness.** Radius-of-gyration ratio against `2.2*n^0.38`, below
about 1.3. It is a GATE, not a tiebreaker: about half of fixed-length designs are
straight helices at a ratio near 2.2, and contact counting alone selects exactly
those. The equivalent RFdiffusion potential is site-dependent - it did nothing at
IL-6 site III and moved GLP1R from 16% to 38%.

**Gate 2, self-consistency.** Binder refolds onto its designed backbone under
about 2 A. **A floor, never a ranking.** Measured: eight sequences on backbone
103 all pass at 0.67-1.82 A and span 6.35 to 25.90 at gate 3. Across backbones it
points the WRONG WAY - the three backbones that failed gate 3 hardest fold better
than the one that produced the best design. Choosing the best-folding sequence
actively selects against grip, so score every gate-2 passer.

**Gate 3, interface confidence.** `pae_interaction` below about 10; saturates
near 31.75. A good gate and a poor ranker, and noisiest exactly where it decides.
Measured: not deterministic even on one node; about 1 in 10 designs move 2-4
units between runs; **one design needs about 3 units of difference to be
resolvable**, a mean over nine designs has a floor near 0.5, and a score within
about 1 of the gate is not a verdict. Pin `--nodelist=` for any comparison and
re-score a few old inputs in every batch to measure the current noise floor.

**Decoy control.** Same backbone and pose, binder sequence scrambled and
randomised. This is the discriminator, not gate 3 alone: real designs have come
out 17-19 units better than their decoys, which is what makes an interface
sequence-specific rather than merely foldable. Watch the cache - the predictor
skips inputs already present in the output directory, which once produced three
bit-identical "replicates".

**Interface energy.** PyRosetta REF15, relax once then clone every arm. **Read
sign and rank only, never magnitude**; a negative dG is not binding. Replicate
noise on `dG_separated` is about 3.9, so 8 kcal is only marginally resolvable. It
has agreed with gate 3 on the floor and disagreed at the top, and on one target
the two methods disagreed on the SIGN of selectivity, which is itself the result:
no measurable selectivity.

**Structural gate battery.** Fixed-backbone alanine scan, 25 s on one core, no
GPU, deterministic. Buried apolar surface area recovers the known MDM2 hotspot
order; contact counting does not, tying the top two and ranking a non-hotspot
above a real one. Gap volume failed outright. Helix propensity is anti-correlated
on an alanine scan by construction. The noise floor is free because SASA is
rotation invariant: 5.3 A^2 at 128 sphere points, so under 16 A^2 is unresolved.

**Footprint and hinge.** Both must key on chain POSITION, not residue id: the
predictor renumbers its output from 1, which silently invalidated one footprint
run and returned 0/0/0 on the first hinge check. For small footprints report the
per-contact fraction on-face, not Jaccard, which divides by the whole face and
crushes a real signal.

**Chirality.** Run it on anything rebuilt. The improper N-C-CA-CB is
-122.3 +/- 3.0 degrees for L on calibrated data; positive means D. Calibrate the
sign before trusting the script - the first version flagged 94 of 94 L residues
as D, and an invariant across independent samples is the signature of a bug.

**Rejected as a gate.** Boltz ipTM: wild type 0.466 against a random 40-mer at
0.502. It does not discriminate, and is in this table so nobody tries it again.

## What the pipeline must therefore do

1. Treat gate 1 and gate 2 as floors that exclude, and carry every passer
   forward; neither may order a pool.
2. Treat gate 3 as the gate, and require either a replicate or a decoy control
   before any single design is called, especially in the 9-11 band.
3. Run the CPU gates first, because they are free, deterministic and have their
   own measurable noise floor, and they are the only ones that can be run without
   a GPU at all.
4. Record, for every number it reports, which node produced it and what the
   noise floor was in that batch. A score without its batch is not evidence.

## What is still missing for this

The CODE for every gate above is in this repository, on
`claude/project-thread-ho43or` and `claude/project-thread-ltdv5c`. The
MEASUREMENTS mostly are not: only three `.sc` score tables are committed, for the
MyBP-C and seq1-core pools and one decoy control. The IL-6 and MDM2 pools, the
CEACAM5 gate-3, paralog and decoy runs, the A3-B3 pool and the interface
energies live on the cluster. They are kilobytes each, and without them the
thresholds in this document cannot be re-derived from data.
