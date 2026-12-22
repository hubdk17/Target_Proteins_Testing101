# The reassembly benchmark

Six proteins with experimentally measured structures, chosen to span the
regimes the layer has to handle rather than to be a training set. Four of them
have two solved states, which is what makes "did the layer get the arrangement
right" a question with more than one right answer.

Built by `86_build_benchmark.py` from raw PDB entries. Fetch those in a
container, NOT on the cluster, through the allowed S3 route:

```
https://pdbsnapshots.s3.us-west-2.amazonaws.com/20260101/pub/pdb/data/structures/all/pdb/pdb<id>.ent.gz
```

| name | states | PDB | length | modelled | offset | regime it tests |
| --- | --- | --- | --- | --- | --- | --- |
| adk | 2 | 4AKE open, 1AKE closed | 214 | 1-214 | +0 | large hinge motion between two states of a small three-domain protein |
| calmodulin | 2 | 1CLL extended, 1PRW collapsed | 148 | 4-147 | +0 | two lobes on a flexible central helix |
| albumin | 1 | 1AO6 | 585 | 5-582 | +0 | long chain, three homologous domains, essentially rigid |
| klenow | 1 | 1KLN | 605 | 324-928 | +323 | two large domains with distinct functions; DNA stripped |
| csrc | 2 | 2SRC autoinhibited, 1Y57 active | 452 | 84-533 | +81 | packed modules, one interface present in both states and one only in the phosphorylated state |
| abl | 1 | 2FO0 | 475 | 65-530 | +56 | **LEAKAGE CONTROL** |

`offset` is what `80_boundaries.py --offset N` needs. It is found by matching
the first 20 modelled residues against SEQRES, never read from the header:
2SRC and 1Y57 declare UniProt mappings that disagree by one residue while
their own numbering is identical, so the header cannot be trusted for this.

Abl's entry needs care and the builder now enforces it. 2FO0's SEQRES is not one
continuous piece of the protein: it fuses residues 1-14 onto 57-531 and adds a
six-residue cloning tag. Folding the whole thing builds a chimera with an
artificial junction, which is exactly what the first run did, so **the first Abl
boundary call, with 495 residues and offset +42, is void**. The entry now folds
SEQRES positions 15-489 only, the continuous 57-531 segment, at offset +56, and
any entry whose chain spans several segments without an explicit choice is
refused rather than quietly fused. The construct also carries an engineered
D382N and a phosphoserine at 69.

## The leakage control, stated plainly

Abl has the same SH3-SH2-kinase architecture as c-Src. If a model is trained
or tuned with c-Src in scope, doing well on Abl demonstrates nothing: the
answer was in the training data in all but name. Abl is here to be the case
that exposes that, so any claim about generalisation has to report Abl
separately and under a stated sequence-identity cutoff.

## Checks the builder makes, and will fail on

- For a two-state protein it compares residue types at every shared residue
  number and refuses to proceed on a single mismatch. Calmodulin's two entries
  are from different species and passed on 143 shared residues; c-Src passed on
  450. Neither was assumed.
- Modified residues are mapped to their parent amino acid in BOTH the
  coordinates and SEQRES. Dropping a phosphotyrosine from SEQRES alone shortened
  the c-Src construct by one residue, which would have put a one-residue frame
  shift into every offset downstream. The c-Src FASTA this script writes is now
  byte-identical to the one we folded, and the offset it derives independently
  is +81, which matches.
- An unmapped residue type in SEQRES stops that protein rather than silently
  writing an X.

## What this is not

Six proteins is a benchmark, not a corpus. Training a model needs thousands of
multi-domain chains, mined at scale. The benchmark exists so that a trained
model can be measured, and so that the measurement is not made on the same
proteins the model learned from.


## Which state did the fold pick? (measured 2026-12-20, `88_state_test.py`)

The two-state proteins answer a question the error matrix cannot.

| protein | vs state A | vs state B | per unit | reading |
| --- | --- | --- | --- | --- |
| adk | open 4AKE **6.05 A** | closed 1AKE **1.87 A** | 0.40-1.47 A against either | domains right, arrangement = the closed state. The two states are 7.13 A apart |
| calmodulin | extended 1CLL **9.95 A** | collapsed 1PRW **10.78 A** | 0.55-1.29 A against either | domains right, arrangement matches NEITHER. The two states are 16.00 A apart |

Both rows have small per-unit numbers beside large whole-chain numbers, so in
both cases the domains are predicted well and only the arrangement is in
question. What differs is whether our own boundary caller knew:

- **calmodulin: the caller said undetermined (22.2 A) and was right.** The
  predicted arrangement is ~10 A from both solved states, i.e. a third
  arrangement that matches nothing measured. Flagging it as an ensemble case was
  the correct call.
- **adk: the caller said one rigid body, nothing to place, and was right about
  the state it saw and silent about the other.** AlphaFold returned the closed
  state at 1.87 A with a predicted-error ceiling of only 17.9 A, the most
  confident fold in the benchmark. Nothing in the matrix says an open state
  exists 7.13 A away.

**So "undetermined" means do not trust the arrangement, and "determined" does
NOT mean the arrangement is the only one.** Predicted error reports confidence in
the structure that was drawn, never the number of structures a protein has. Any
assembler trained on single predicted arrangements inherits exactly this blind
spot, and the benchmark's two-state entries are what would catch it.

## The arrangement generator (`89_enumerate.py`, 2026-12-20)

What the state test above says is missing: a single prediction can be confident
and incomplete, so the layer should return SEVERAL individually plausible
arrangements of the same domains. This tool does that for a two-unit protein.
It keeps each unit exactly as predicted, holds the first fixed, and places the
second with a uniform random orientation and a junction distance drawn from the
end-to-end distribution of a disordered chain of the right length, rejecting
backbone clashes. It then picks a diverse subset and, given solved structures,
reports how close it gets beside the single prediction's own score.

**Calmodulin, 20,000 draws, 16% accepted (seed 7):**

| reference | single prediction | best sampled | best of the 50 kept |
| --- | --- | --- | --- |
| extended 1CLL | 9.83 A | **3.55 A** | 4.79 A |
| collapsed 1PRW | 10.83 A | **3.21 A** | 6.26 A |

So the set covers BOTH solved states to about 3.5 A while the single prediction
is about 10 A from both. The two states are 16.0 A apart from each other, so
these are genuinely different arrangements and not one answer counted twice.
Read that next to the fabricated-state control below before drawing a
conclusion from it: the coverage is real, the implied discrimination is not.

Search and selection are reported separately on purpose. The sampling finds
3.2-3.6 A; the diverse subset we keep holds 4.8-6.3 A, because a greedy
maximum-spread selection favours extremes over cluster centres. That is a
selection problem, not a search problem, and conflating the two would hide it.

**Controls, corrected 2026-12-22.** Two were run; one behaved as documented and
one overturned a claim made here earlier.

*Impossible junction.* Rerun with `--bonds 2`. Acceptance collapses from 15.8%
to 0.4%, a 40-fold drop, so the linker model is doing real work in deciding what
is accepted. **But the gain does NOT collapse**: at matched 20,000 draws it is
+2.28 A against extended and +5.72 A against collapsed. The figure of +0.28 A
printed here before was measured on a 2,000-draw control against a 20,000-draw
main run - an unequal comparison - and it quoted only the extended state. A
short junction forces compact arrangements and collapsed calmodulin is compact,
so even an impossible linker reaches within about 5 A of it.

*Fabricated states.* Ten "states" were built by rotating the second lobe of
1CLL about the junction by a uniform random amount; nobody has measured these
arrangements. The same 3,166 accepted arrangements reach them at **2.95 to
5.74 A**, against 3.55 and 3.21 A for the two real solved states. **The set is
no closer to the real states than to invented ones.**

So the honest statement of this result is narrower than the one first written
here. The set COVERS the space of plausible arrangements, both solved states
included, where the single prediction covers neither - and it covers arbitrary
arrangements just as well. **Enumeration is not identification.** Choosing the
right member needs information the method does not have, which is the same wall
the steering experiments hit in the p53 arm. Do not describe this tool as
recovering a missing state.

**Out of scope in this version:** adenylate kinase. Its motion is two inserted
subdomains moving against a core that is discontinuous in sequence (1-29 plus
68-117 plus 161-214), and this tool assumes two contiguous units joined by one
linker. Handling discontinuous units is the obvious extension, and adk is the
case that would test it.

## Abl after the construct fix (2026-12-20)

Refolded from the continuous 57-531 segment: pLDDT 84.1, pTM 0.738, against
79.8 and 0.62 for the chimera. The last recycle still moved 5.2 A, where c-Src's
moved 0.5 A, so this fold had not settled.

Units: 82-141, 142-238, 253-531 - the same SH3 / SH2 / kinase architecture the
caller found in c-Src, including the merge of the kinase across its loop.
**The fix changed the answer:** SH3-to-kinase was SATURATED at 25.6 A in the
chimeric run and is 21.9 A, weak, now. The earlier Abl numbers were an artefact.

Interdomain error, Abl against c-Src: 12.4 / 21.9 / 12.5 A versus 7.8 / 12.9 /
11.6 A. Every pair is worse. Measured in their crystals, with residues within 4
of a unit boundary excluded so the peptide bond at the junction is not counted
as an interface:

| pair | Abl 2FO0 | c-Src 2SRC |
| --- | --- | --- |
| SH3-SH2 | 0 contacts, closest 6.96 A | 0 contacts, closest 7.05 A |
| SH3-kinase | 34, closest 2.68 A | 32, closest 2.80 A |
| SH2-kinase | **129**, closest 2.56 A | **70**, closest 2.78 A |

So Abl has the same SH3-kinase interface and nearly twice the SH2-kinase
interface, and AlphaFold is nonetheless less sure of its arrangement.
**Confidence does not track interface size**, which is a warning for any model
trained to use predicted confidence as a stand-in for contact.

Caution for the merge threshold: Abl's kinase halves merge at a ratio of 1.39
against a cutoff of 1.5, where c-Src's were at 1.25. The margin is thinner than
the first protein suggested, and a case landing between 1.39 and 1.5 would be
decided by the cutoff rather than by the data.

`--scores FILE` writes one row per accepted arrangement with its distance to
every reference, which is what the controls above were read from.
