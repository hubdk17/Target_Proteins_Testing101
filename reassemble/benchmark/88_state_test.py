#!/usr/bin/env python3
"""Which solved state did the fold actually pick?

For a benchmark protein with two solved states, fits the predicted model onto
each reference over all shared CA, and also fits each structural unit on its
own. The pair of numbers is the whole point: a large whole-chain RMSD beside
small per-unit RMSDs means the domains are right and the ARRANGEMENT is what
differs, which is the only thing the reassembly layer is about.

Reads the units from the boundary call rather than from an annotation, so the
comparison is made on the same segments the layer would use.

  python3 88_state_test.py <predicted.pdb> <units> <ref:label> [<ref:label> ...]

<units> is a comma-separated list like 9-71,85-145.
Stdlib only, uses the validated superposition from 85_steer.py.
"""
import importlib.util
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
_s = importlib.util.spec_from_file_location("st", os.path.join(HERE, "..", "85_steer.py"))
st = importlib.util.module_from_spec(_s)
_s.loader.exec_module(st)


def ca(path):
    out = {}
    for ln in open(path):
        if ln.startswith("ATOM") and ln[12:16].strip() == "CA":
            out[int(ln[22:26])] = [float(ln[30 + 8 * i:38 + 8 * i]) for i in range(3)]
    return out


def main(argv):
    if len(argv) < 3:
        print(__doc__)
        return 2
    pred = ca(argv[0])
    units = []
    for part in argv[1].split(","):
        a, z = part.split("-")
        units.append((int(a), int(z)))
    print("# predicted %s, %d CA" % (os.path.basename(argv[0]), len(pred)))
    print("# a big whole-chain number beside small per-unit numbers = right "
          "domains, wrong arrangement")
    best = None
    for spec in argv[2:]:
        path, _, label = spec.partition(":")
        ref = ca(path)
        common = sorted(set(pred) & set(ref))
        if len(common) < 20:
            print("%-22s only %d shared residues - check the offset" % (label, len(common)))
            continue
        whole = st.superpose_rmsd([pred[r] for r in common], [ref[r] for r in common])
        parts = []
        for a, z in units:
            rs = [r for r in common if a <= r <= z]
            parts.append("%d-%d %.2f" % (
                a, z, st.superpose_rmsd([pred[r] for r in rs], [ref[r] for r in rs])))
        print("%-22s n=%3d  whole %6.2f A   units: %s"
              % (label or path, len(common), whole, "  ".join(parts)))
        if best is None or whole < best[1]:
            best = (label or path, whole)
    if best:
        print("\nclosest state: %s at %.2f A" % best)
        print("NOTE: closest is not the same as correct, and a confident fold of "
              "ONE state says nothing about whether another exists.")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
