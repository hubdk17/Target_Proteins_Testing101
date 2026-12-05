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

    iam = InterfaceAnalyzerMover("A_B")   # chain A (binder) vs chain B (target)
    iam.set_scorefunction(sf)
    iam.set_pack_separated(True)
    iam.set_compute_separated_sasa(True)
    iam.apply(pose)

    if first:   # show the accessors this build exposes, once, in case names differ
        print("# API:", [m for m in dir(iam)
                         if any(k in m.lower() for k in ("dg", "sasa", "energy"))])
        first = False

    try:
        dG = iam.get_interface_dG()
    except Exception as e:
        dG = float("nan"); print("# dG error:", e)
    try:
        dsasa = iam.get_interface_delta_sasa()
    except Exception as e:
        dsasa = float("nan"); print("# dSASA error:", e)

    print("%-28s %13.3f %12.1f %11.1f" % (os.path.basename(pdb), dG, dsasa, total))
