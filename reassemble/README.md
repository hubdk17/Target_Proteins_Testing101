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

### `83_compare_arrangement.py` - is the ensemble anywhere near reality?

Scores every model against a known arrangement by fitting all four domains at
once under all 24 chain assignments, plus a superposition-free fingerprint (the
six sorted inter-domain centroid distances) so a good fit of one domain cannot
fake a good arrangement. The reference for p53 is `reference/3kmd_dbd_tetramer.pdb`
(PDB 3KMD, the DNA-binding domain on a full consensus site as a self-assembled
tetramer; DNA stripped). `--stride 4` subsamples residues and changes the RMSD
by under 0.2 A, which makes a 500-model ensemble affordable.

Result on the first ensemble: best of 20 at **27.7 A**, spread 27.7-38.9 A.
Random legal placement does not find the biological arrangement. The layer
filters; it does not steer.

The rotation comes from Horn's quaternion method. An earlier version used a
polar decomposition and silently returned reflections for about half the models,
flattering the RMSD by up to 2.2 A. Controls: self-fit 0.0000, pure rotation
0.0000, mirror image rejected at 15.1 A, 3KMD's own protomers 0.33 A apart.

### `84_reachability.py` - could the sampler ever get there?

Docks the anchor against the reference arrangement over six degrees of freedom,
minimising the worst junction gap subject to no clash, trying all four chain
pairings. Reports the worst gap and where it sits in the end-to-end distribution
of a disordered chain of that length.

Result for p53: **reachable**. Best clash-free placement has its worst linker
spanning 20.5 A, the 75th percentile for a 35-bond disordered linker, with
4.3 A of clearance between the two bodies. Two junctions are short (6-7 A) and
two are long (20.5 A), and the answer is identical from two independent seeds.
So the real arrangement is inside the space the sampler explores; what is
missing is an objective, not a redesign.

Controls: with the linker artificially shortened to 2 bonds the same search
correctly returns NOT reachable, so the verdict can fail. The clash grid is
built conservatively (marked region grown by half a cell diagonal), so a pose
that passes the grid is guaranteed to pass an exact distance check - an earlier
version passed poses that were really 0.6-2.9 A apart.

### `85_steer.py` - steering, and what actually limits it

Optimises the four placements against a chosen objective, with the reference
used only to score. Arms: `fingerprint` (six inter-domain centre distances),
`xlink xN` (N specific residue-pair distances, crosslink style, permutation
invariant because a crosslink cannot tell homotetramer copies apart), and
`oracle` (the arrangement RMSD itself, as a ceiling). A linker-plausibility term
penalises spans beyond the 90th percentile.

It also reports two numbers that make the arms readable:

- **the floor.** Placing one copy of the domain optimally on each reference
  chain scores about 1.4 A on the scoring set. Any arm far above that is limited
  by the search, not by its restraints.
- **does the objective hold the answer?** Starting the optimiser AT the ideal
  arrangement (reconstructed by fitting `reachability_pose.pdb` back onto the
  anchor's own frame), every objective keeps it: fingerprint drifts 1.4 -> 2.6 A,
  8 crosslinks -> 2.0 A, 32 crosslinks -> 1.9 A.

From random starts the same objectives reach 26.9, 20.4, 17.7 A, with the oracle
at 13.0 A. **So the objectives are informative and local refinement works; it is
global search that fails.** The practical consequence: get an approximate
placement from somewhere - rigid-body docking as in 84, a low-resolution map, a
homologue - and the refinement will hold it.

### The clash rule, and why it is backbone-only

p53's own crystal arrangement has inter-domain heavy-atom contacts at 2.4-2.7 A.
Rebuilding that arrangement from our independently predicted domain model gives
side-chain overlaps of 0.5-2.0 A, because AlphaFold predicts the conformers of a
FREE domain and a real interface repacks them. An all-atom clash cutoff
therefore **rejects the right answer**: with it, the ideal arrangement fails our
own constraints. On backbone atoms the same arrangement is clean at 3.7 A, and
the crystal's backbone minima are 4.3-5.1 A. So clash detection runs on N, CA, C
and O, and side-chain overlap is reported as repacking work rather than as a
clash. Runs made before 2026-12-17 used all heavy atoms; set
`clash_backbone_only: false` to reproduce them.

## Running it

```
cd ~/rfd/scripts && git checkout claude/project-thread-5mn98g && git pull && cd ~/rfd
CFG=scripts/reassemble/p53_assembly.json \
SCORES=scripts/results/af_p53_full/p53_full_1-393_scores_rank_001_alphafold2_ptm_model_1_seed_000.json \
OUT=reassembly/p53 sbatch --job-name=p53asm scripts/reassemble/82_reassemble.sbatch
```

Everything at once, 500 models:

```
CFG=scripts/reassemble/p53_assembly.json \
REF=scripts/reassemble/reference/3kmd_dbd_tetramer.pdb REACH=1 \
N_MODELS=500 MAX_TRIES=40000 STRIDE=4 \
OUT=reassembly/p53_500 sbatch --job-name=p53asm scripts/reassemble/82_reassemble.sbatch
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
