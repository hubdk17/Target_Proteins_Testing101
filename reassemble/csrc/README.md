# Second test protein: c-Src

Why this one, after p53. p53 is the hard regime by construction: its
interdomain PAE is at the ceiling, its DBD-OD linker is 32 residues, and the
assembly is held by a fourfold oligomerisation core rather than by a
domain-domain interface. A layer tested only there could be right about p53 and
wrong about proteins whose domains actually touch. c-Src is the opposite
regime: SH3, SH2 and the kinase domain pack against each other.

## Input

`csrc_full.fasta` - 452 residues, the SEQRES of PDB 1Y57 chain A (identical to
2SRC chain A). FASTA position 1 = author residue 82 of both entries, so
`--offset 81` registers a scores file onto the reference numbering.

NUMBERING TRAP, checked not assumed: 2SRC and 1Y57 declare DIFFERENT UniProt
mappings in their DBREF records (auth 83 -> P12931 85 and 86 respectively), but
their author numbering is the SAME: all 450 residues they share have identical
residue types, and both chains are continuous with no numbering gaps. So the two
references are directly comparable to each other without renumbering, and we
work in that shared author numbering rather than in either declared UniProt
frame. Do not use DBREF to align these two.

## References (protein only, chain A, altloc A, hydrogens dropped)

- `../reference/2src_autoinhibited.pdb` - 2SRC, 3611 atoms, residues 84-533.
  Phosphorylated: the deposited PTR 527 is kept as TYR with its phosphate atoms
  removed, so the file is a plain protein structure.
- `../reference/1y57_active.pdb` - 1Y57, 3600 atoms, residues 82-533.
  Unphosphorylated at the same position.

Both fetched through the pdbsnapshots S3 route, not on the cluster.

## What the two references actually differ in (measured, not recalled)

Superposition-free, so none of it depends on a fit:

| quantity | 2SRC | 1Y57 |
| --- | --- | --- |
| SH3-SH2 centroid distance | 28.2 A | 27.8 A |
| SH3-kinase centroid distance | 36.5 A | 37.9 A |
| SH2-kinase centroid distance | 36.0 A | 53.5 A |
| radius of gyration | 24.3 A | 29.1 A |
| SH3-kinase heavy-atom contacts <4.5 A | 32 (closest 2.80 A) | 32 (closest 3.55 A) |
| SH2-kinase heavy-atom contacts <4.5 A | 70 (closest 2.78 A) | 0 (closest 11.27 A) |

Segments used: SH3 84-145, SH2 150-248, kinase 267-520. These are annotation,
not a boundary call; `80_boundaries.py` makes the call that the layer uses.

Read: the SH3-kinase contact is present in BOTH forms, while the SH2-kinase
contact is present in one and absent in the other. That is a better test than a
single reference gives, because it separates two questions the layer should
answer differently - a pair held in both states, and a pair whose placement is
state-dependent.

Fitting the kinase domains of the two forms onto each other leaves a 3.7 A
residual over 254 CA, with the 260-520 range at 1-2 A mean displacement and the
whole SH3-SH2 unit far off. The size of that displacement is NOT quoted as a
conformational amplitude here; it needs its own pass with
`83_compare_arrangement.py` once the domains have been called.

## First step

Fold the full construct on a GPU node and read the boundaries. Written-down
prediction, before measuring: the SH3-kinase and SH2-kinase interdomain PAE will
come back DETERMINED, not saturated - the opposite verdict from p53. If it comes
back saturated for a pair that has 32 heavy-atom contacts in both crystal forms,
the boundary caller is reporting something other than what it claims to.
