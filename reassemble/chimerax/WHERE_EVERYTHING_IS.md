# p53 reassembly + c-Src: what to open in ChimeraX, and what the colours mean

Everything here is in ONE folder. Put the whole folder on the laptop, e.g.
`C:\Users\HP\Desktop\p53_reassembly`, then in ChimeraX:

```
cd C:/Users/HP/Desktop/p53_reassembly
open view_1_p53_answer.cxc
```

These files came from the project, not from the cluster, so they arrive as
message attachments rather than over a transfer. The cluster's own copies of the
run outputs are in `~/rfd/reassembly/p53/` and in the scripts repo under
`reassemble/` on branch `claude/project-thread-5mn98g`.

## The structures

| # | File | What it is | Where it came from | Chains | Numbering | B-factor column |
| --- | --- | --- | --- | --- | --- | --- |
| 01 | `01_p53_target_3kmd.pdb` | The experimental answer: four p53 DNA-binding domains as they sit on DNA | PDB 3KMD, protein only, DNA chains stripped | A, B, C, D | 95-291, UniProt P04637 | real crystallographic B, 9-143. **Do not colour this one by the AlphaFold palette** |
| 02 | `02_p53_core_docked.pdb` | Our oligomerisation core in the best clash-free placement found against 01 | `84_reachability.py`, seed 11 | A, B, C, D | 326-355 | all zero, carries no information |
| 03 | `03_p53_random_best.pdb` | Best of 500 random legal arrangements, 24.76 A from the answer | `81_assemble.py`, model 405 of the 500-model sweep | A, B, C, D | 95-355 with a deliberate gap at 294-325 | pLDDT inherited from the domain models, 58-98 |
| 04 | `04_p53_random_median.pdb` | A median member of the same 500, 32.7 A | same run, model 173 | A, B, C, D | same | same |
| 05 | `05_p53_core_input.pdb` | The anchor the layer starts from: predicted oligomerisation tetramer | earlier prediction, `p53_OD_tetramer_AF2.pdb` | A, B, C, D | **local, 1-42** (add 318 for P04637) | pLDDT 28-97 |
| 06 | `06_p53_dbd_input.pdb` | The mobile domain the layer places: predicted DNA-binding domain | earlier prediction, `p53_DBD_AF2.pdb` | A | **local, 1-219** (add 93 for P04637) | pLDDT 34-98 |
| 07 | `07_p53_fulllength_af2.pdb` | Full-length p53 predicted in one go: the reason the protein has to be split | job 265648 | A | 1-393 | pLDDT 28-98 |
| 08 | `08_p53_core_dimer_af2.pdb` | Ordered core, residues 95-355, folded as a dimer | job 265652 | A, B | **local, 1-261** (add 94 for P04637) | pLDDT 19-98 |
| 09 | `09_csrc_autoinhibited_2src.pdb` | c-Src, phosphorylated and autoinhibited | PDB 2SRC, chain A, protein only, phosphate atoms removed from the modified tyrosine | A | 84-533, author numbering | crystallographic B |
| 10 | `10_csrc_active_1y57.pdb` | c-Src, unphosphorylated | PDB 1Y57, chain A, protein only | A | 82-533, **same author numbering as 09** | crystallographic B |

Two numbering cautions that cost real time, both already handled in these files:

- Files 05, 06 and 08 are numbered from 1, locally. The offsets above are the
  ones the layer's config files apply. Files 01-04, 07, 09 and 10 are already in
  a numbering you can read directly.
- Files 09 and 10 declare *different* UniProt mappings in their original header
  records, off by one from each other, but their author numbering is identical.
  That was checked by comparing residue types across all 450 shared positions.
  Align them on author numbering, never on the headers.

## The scenes

| Scene file | Opens | Question it answers |
| --- | --- | --- |
| `view_1_p53_answer.cxc` | 01 + 02 | What is the layer trying to reproduce, and does the target arrangement even fit together? |
| `view_2_p53_random.cxc` | 03, 04, 01 | What does random legal placement produce instead? |
| `view_3_p53_confidence.cxc` | 07, 08 | Why split the protein at all? |
| `view_4_csrc_states.cxc` | 09 + 10 | What makes c-Src the opposite regime from p53? |

## What each colour means

| Scene | Colour | Meaning |
| --- | --- | --- |
| 1 | cornflower blue, sky blue, sea green, pale green | the four DNA-binding domain copies of the experimental arrangement, one shade each, so you can see which copy pairs with which core chain |
| 1 | orange-red | our oligomerisation core, all four chains, docked |
| 1 | black dashed lines | the four linker spans, 6.0, 7.1, 20.5 and 20.5 A. They are gaps, not bonds: the linker is deliberately not built |
| 2 | orange-red | oligomerisation core region, residues 326-355 |
| 2 | blue-grey | the four placed DNA-binding domains |
| 2 | faint khaki | the experimental answer, for contrast |
| 3 | blue through orange | per-residue confidence, blue confident and orange not. This is the AlphaFold palette and it is only valid on files 03-08, whose B-factor column holds pLDDT |
| 4 | medium purple / plum | SH3 domain, strong colour = autoinhibited state, pale = unphosphorylated state |
| 4 | goldenrod / khaki | SH2 domain, same convention |
| 4 | grey | kinase domain, the part the two states are fitted on |

**Chain size, so it is not misread.** Nothing in these files encodes a quantity
in the size of a chain. In scene 1 the four long chains are DNA-binding domains
of 197 residues each and the four short ones are oligomerisation segments of 30
residues each; that is simply what those domains are. In scene 4 all the chains
are one molecule of 450-452 residues. Cartoon thickness is ChimeraX's default
secondary-structure ribbon, not a measurement either.

## Useful things to type once a scene is open

```
color bfactor #1 palette alphafold      # confidence colouring, files 03-08 only
hide #1 models                          # drop a model from view
distance #1/A:291@CA #2/B:326@CA        # measure any junction yourself
contacts #1 restrict #2 distanceOnly 4.5   # list the contacts between two bodies
measure center #1/A                     # centroid of one chain
```

For the clash question specifically: the layer tests clashes on backbone atoms
(N, CA, C, O) and not on side chains, because the experimental arrangement
itself has side-chain overlaps of 0.47 to 2.04 A when rebuilt from our predicted
domain. If you run ChimeraX's own `clashes` command on scene 1 you will see
those side-chain overlaps, and they are expected: a real interface repacks its
side chains, and our domain model carries the conformers of a free domain.
