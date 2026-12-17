#!/usr/bin/env python3
"""
HINGE CHECK for a multi-domain target. Our gate-3 assumes the target is RIGID: AF2 gets the
designed complex as its initial guess and pae_interaction is read off the result. If the
target is two domains on a hinge, AF2 can re-angle them, and then a large
target_aligned_rmsd and a poor pae_interaction say nothing about the binder.

For each design it superposes the AF2 output's target chain onto the INPUT complex's target
chain three ways - whole chain, domain 1 only, domain 2 only - and prints all three RMSDs.
  whole large + each domain small  => HINGE: the gate is mis-specified for this target.
  whole large + domains also large => the target really did distort or the binder dragged it.

  SET=cea5a3b3 SPLIT=592 DESIGNS="cea5a3b3_00 cea5a3b3_16" python3 scripts/78_hinge_check.py
Env: SET, SPLIT (first residue of domain 2, in the INPUT complex's numbering), DESIGNS
(empty = all), TARGET_LEN.
"""
import glob
import os
import gemmi

ROOT = os.path.expanduser("~/rfd")
SET = os.environ.get("SET", "cea5a3b3")
SPLIT = int(os.environ.get("SPLIT", "592"))
TARGET_LEN = int(os.environ.get("TARGET_LEN", "177"))
IN = os.path.join(ROOT, "cplx_in", SET)
OUT = os.path.join(ROOT, "cplx_out", SET)

DES = os.environ.get("DESIGNS", "").split()
if not DES:
    DES = sorted(os.path.basename(p)[:-len("_af2pred.pdb")]
                 for p in glob.glob(os.path.join(OUT, "*_af2pred.pdb")))
print("set=%s split=%d (domain 2 starts here)  designs=%d" % (SET, SPLIT, len(DES)))


def target_chain(path):
    st = gemmi.read_structure(path)
    st.setup_entities()
    st.remove_ligands_and_waters()
    cands = [ch for ch in st[0] if len(ch.get_polymer()) == TARGET_LEN]
    return cands[0] if cands else None


def cas(chain, lo=None, hi=None):
    """CA positions keyed by POSITION IN THE CHAIN (1-based), not by residue number.
    predict.py renumbers its output from 1 whatever the input said, so matching on
    seqid.num returns an empty intersection - that is what the first run of this
    script hit (0/0/0 matched CAs). Chain order is the only stable key."""
    out = {}
    i = 0
    for r in chain:
        a = r.find_atom("CA", "*")
        if a is None:
            continue
        i += 1
        if lo is not None and i < lo:
            continue
        if hi is not None and i > hi:
            continue
        out[i] = a.pos
    return out


def rmsd(ref, mov):
    keys = sorted(set(ref) & set(mov))
    if len(keys) < 4:
        return None, 0
    p1 = [ref[k] for k in keys]
    p2 = [mov[k] for k in keys]
    sup = gemmi.superpose_positions(p1, p2)
    return sup.rmsd, len(keys)


print("%-18s %8s %8s %8s   verdict" % ("design", "whole", "dom1", "dom2"))
hinge = 0
for d in DES:
    pin = os.path.join(IN, d + ".pdb")
    pout = os.path.join(OUT, d + "_af2pred.pdb")
    if not (os.path.isfile(pin) and os.path.isfile(pout)):
        print("%-18s MISSING input or output" % d)
        continue
    ti, to = target_chain(pin), target_chain(pout)
    if ti is None or to is None:
        print("%-18s no %d-residue target chain found" % (d, TARGET_LEN))
        continue
    # SPLIT is given as a residue number in the INPUT's numbering; convert to a position.
    first = next(r.seqid.num for r in ti if r.find_atom("CA", "*"))
    psplit = SPLIT - first + 1
    rw, nw = rmsd(cas(ti), cas(to))
    r1, n1 = rmsd(cas(ti, hi=psplit - 1), cas(to, hi=psplit - 1))
    r2, n2 = rmsd(cas(ti, lo=psplit), cas(to, lo=psplit))
    if None in (rw, r1, r2):
        print("%-18s too few matched CAs (%d/%d/%d)" % (d, nw, n1, n2))
        continue
    v = ""
    if rw > 3.0 and max(r1, r2) < 1.5:
        v = "HINGE"
        hinge += 1
    elif rw > 3.0:
        v = "distorted"
    print("%-18s %8.2f %8.2f %8.2f   %s" % (d, rw, r1, r2, v))
print("\n%d of %d designs show the hinge pattern (whole >3 A, both domains <1.5 A)"
      % (hinge, len(DES)))
