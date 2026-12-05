#!/usr/bin/env python3
"""
Target-agnostic PyRosetta REF15 interface energy for binder/target AF2-output
complexes. This is the general version of pub/scripts/90_interface_energy.py
WITHOUT its IL-6-specific W157A/K120A mutation arm (that arm hardcodes SITES
{157:TRP,120:LYS} and refuses to run on any other target).

Run on the AF2 OUTPUTS (*_af2pred.pdb): chain A = binder, chain B = target, both
full side chains. Relax once (constrained to start) to take out model clashes,
then InterfaceAnalyzer on the A_B interface.

WHAT THIS NUMBER IS: a Rosetta REF15 score difference on a predicted model. NOT a
binding free energy; units are not trustworthy kcal/mol. Read the SIGN and the
RANK ACROSS DESIGNS, never the magnitude. A negative dG_separated is favourable
but does not prove binding.

Usage:  python 71_iface_score.py <af2pred.pdb> [more.pdb ...]
Env:    RELAX=0 to skip the relax (default 1 = one constrained FastRelax).
"""
import os
import sys

import pyrosetta
from pyrosetta import pose_from_pdb
from pyrosetta.rosetta.protocols.analysis import InterfaceAnalyzerMover

RELAX = os.environ.get("RELAX", "1") not in ("", "0")

pyrosetta.init("-mute all -ignore_unrecognized_res -detect_disulf false")
sf = pyrosetta.get_fa_scorefxn()  # ref2015 / REF15

print("%-28s %13s %12s %11s" % ("design", "dG_separated", "dSASA", "total_score"))
print("-" * 68)

first = True
for pdb in sys.argv[1:]:
    pose = pose_from_pdb(pdb)
    if RELAX:
        from pyrosetta.rosetta.protocols.relax import FastRelax
        fr = FastRelax(sf, 1)
        fr.constrain_relax_to_start_coords(True)
        fr.apply(pose)
    total = sf(pose)

    # This build's InterfaceAnalyzerMover takes no string interface; use the
    # inter-chain jump (jump 1 in a 2-chain binder/target pose). Constructor:
    # (interface_jump, tracer, scorefxn, compute_packstat, pack_input, pack_separated)
    iam = InterfaceAnalyzerMover(1, False, sf, False, False, True)
    if first:
        print("# IAM API:", [m for m in dir(iam)
                             if any(k in m.lower() for k in ("dg", "sasa", "energy"))])
        first = False
    try:
        iam.apply(pose)
        dG = iam.get_interface_dG()
        dsasa = iam.get_interface_delta_sasa()
        print("%-28s %13.3f %12.1f %11.1f" % (os.path.basename(pdb), dG, dsasa, total))
    except Exception as e:
        print("# ERROR on %s: %r" % (os.path.basename(pdb), e))
