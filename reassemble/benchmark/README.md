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
