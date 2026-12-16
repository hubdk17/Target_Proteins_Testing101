# Domain-reassembly layer

A large protein defeats the per-structure pipeline. The way round it is to cut
the chain into domains the pipeline handles well, run each domain through, and
then put the domain models back together. This directory is the "putting back
together" step.

p53 is the prototype. Everything here is target-agnostic: another protein needs
a new config JSON, not new code.

## What the measurements on p53 established

Three folds on a GPU node, read per domain instead of globally:

| run | what it says |
|---|---|
| full chain, 393 aa (job 265648) | DBD scores 88.4 inside the full chain and 88.5 folded alone. **Folding does not degrade on the big chain.** The global drop to pLDDT 71.7 is dilution by disordered regions. |
| same run, PAE by block | DBD internal 3.7 A, oligomerisation domain internal 3.9 A, **between them 25.2 A against a 31.4 A ceiling**. The relative orientation is undetermined. |
| ordered core x2, 522 aa (job 265652) | **ipTM 0.198** - reads as "no complex". But the two oligomerisation domains are predicted at **4.5 A** and superpose on NMR structure **1OLG at 0.98 A over 60 CA**. The global score averaged a correct interface with two unplaced domains and called it a failure. |

So: the pipeline fails at **assembly**, not at folding; and a global confidence
number is the wrong instrument for judging an assembly. Both conclusions are
built into the tools below.

## The tools

### `80_boundaries.py` - where the domains actually are

Reads a full-chain AF2 scores JSON and reports ordered cores, the linkers
between them, and the predicted error within and between every pair of cores.
The between-core number is the orientation test: at the matrix ceiling, no
placement method recovers an orientation the fold never had, and the honest
output is an ensemble.

On p53 it returns cores 95-293 and 326-355 and a 32-residue linker. Our
labelled domains (94-312, 319-360) carried disordered flanks, which made the
linker look six residues long when it is 32 - a 125 A reach instead of 21 A.
That is why boundaries are read from the fold and not from our own labels.

### `81_assemble.py` - the placement layer

- An **anchor** sub-assembly is held fixed. For p53 that is the oligomerisation
  tetramer, which is the one part we have verified against experiment.
- One copy of the **mobile** domain is placed per anchor chain. Its coordinates
  are never altered, so validated cores stay validated by construction.
- Orientation is sampled uniformly. The junction gap is sampled from the
  end-to-end distance distribution of a self-avoiding disordered chain
  (`R0 * N^nu`, `R0` 1.927 A, `nu` 0.598; des Cloizeaux shape), not from a flat
  range up to the fully extended limit. A 33-bond linker reaches 125 A at full
  stretch but averages about 16 A, and that difference is the whole constraint.
- Placements are rejected on a CA prefilter and then on heavy-atom clash.
- Output: an ensemble of PDB models, a **per-junction scorecard**, and an
  ensemble summary. No single score is emitted for a model.

The linker is **not** built. No atoms are invented, so nothing can come back as
a D-amino acid; the output carries a deliberate numbering gap. If a later
version builds linkers, run `44_chirality_check.py` on everything it writes.

The run prints its own acceptance rate and warns if the clash gate rejected
nothing, because a gate that cannot fail is not a gate.

## Running it

```
cd ~/rfd/scripts && git checkout claude/project-thread-5mn98g && git pull && cd ~/rfd
CFG=scripts/reassemble/p53_assembly.json \
SCORES=scripts/results/af_p53_full/p53_full_1-393_scores_rank_001_alphafold2_ptm_model_1_seed_000.json \
OUT=reassembly/p53 sbatch --job-name=p53asm scripts/reassemble/82_reassemble.sbatch
```

Read it with:

```
tail -60 $(ls -t ~/rfd/logs/p53asm_*.out | head -1); ls ~/rfd/reassembly/p53/
```

## What the output is, and is not

Each model is a legal arrangement, not a solved structure. The DBDs are
unplaced by the fold, so the ensemble describes what is *allowed*, and its
spread is the honest statement of what we do not know. Reading one member as
"the structure of p53" would be the same mistake as reading ipTM 0.198 as "no
complex".
