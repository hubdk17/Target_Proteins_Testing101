#!/usr/bin/env python3
"""Step 3 of the reassembly layer: does the ensemble contain a known arrangement?

The placement layer samples arrangements the fold does not determine. That is
honest but untested. This asks the falsifiable question: for an arrangement we
know is real, how close does the ensemble get?

For p53 the reference is PDB 3KMD - the DNA-binding domain bound to a full
consensus site as a self-assembled tetramer, four protein chains in real p53
numbering. It carries no oligomerisation domain, so the comparison is purely
the relative arrangement of the four DBD copies, which is exactly the variable
the layer leaves free.

Two numbers per model, both permutation-aware (the chain labelling is arbitrary,
so all 24 assignments are tried and the best is reported):

  arrangement_rmsd  CA RMSD of all four domains at once after one optimal
                    superposition (proper rotation, quaternion method). The
                    direct answer.
  fingerprint_dev   mean absolute difference of the six sorted inter-domain
                    centroid distances. A coarse, superposition-free descriptor
                    that cannot be fooled by a good fit of one domain.

A large RMSD across the whole ensemble is a real result, not a failure: it says
random legal placement does not stumble onto the biological arrangement, and so
the layer needs a term that steers rather than only filters.

  python3 reassemble/83_compare_arrangement.py [--stride N] <reference.pdb> <model.pdb> ...

--stride subsamples the residues used (every Nth). The arrangement RMSD is a
rigid-body quantity, so a stride of 4 changes it by a few hundredths of an
angstrom and makes a 500-model ensemble affordable. Checked, not assumed:
compare a small ensemble at stride 1 and 4 before trusting it on a big one.

Stdlib only.
"""
import itertools
import math
import os
import sys


def read_ca(path, lo=None, hi=None):
    out = {}
    for line in open(path):
        if line.startswith("ATOM") and line[12:16].strip() == "CA":
            r = int(line[22:26])
            if lo is not None and not (lo <= r <= hi):
                continue
            out.setdefault(line[21], {})[r] = (
                float(line[30:38]), float(line[38:46]), float(line[46:54]))
        elif line.startswith("ENDMDL"):
            break
    return out


def dist(a, b):
    return math.sqrt(sum((a[i] - b[i]) ** 2 for i in range(3)))


def centroid(pts):
    n = len(pts)
    return tuple(sum(p[i] for p in pts) / n for i in range(3))


def superpose_rmsd(P, Q):
    """RMSD after optimal rigid superposition of P onto Q (Horn 1987).

    The rotation is obtained from the largest eigenvalue of Horn's 4x4
    symmetric matrix, i.e. via a unit quaternion, which is a PROPER rotation by
    construction. (An earlier version used a polar decomposition of the
    covariance matrix and silently returned reflections for some inputs - a
    reflected fit flatters the RMSD and is not a superposition.)
    """
    n = len(P)
    cp, cq = centroid(P), centroid(Q)
    Pc = [[p[i] - cp[i] for i in range(3)] for p in P]
    Qc = [[q[i] - cq[i] for i in range(3)] for q in Q]
    S = [[sum(Pc[k][i] * Qc[k][j] for k in range(n)) for j in range(3)] for i in range(3)]
    (xx, xy, xz), (yx, yy, yz), (zx, zy, zz) = S
    N = [[xx + yy + zz, yz - zy, zx - xz, xy - yx],
         [yz - zy, xx - yy - zz, xy + yx, zx + xz],
         [zx - xz, xy + yx, -xx + yy - zz, yz + zy],
         [xy - yx, zx + xz, yz + zy, -xx - yy + zz]]
    # largest eigenvalue by shifted power iteration (Gershgorin shift makes the
    # shifted matrix positive semidefinite, so the dominant eigenvalue is the
    # one we want)
    shift = max(sum(abs(v) for v in row) for row in N)
    M = [[N[i][j] + (shift if i == j else 0.0) for j in range(4)] for i in range(4)]
    v = [1.0, 0.5, 0.25, 0.125]
    lam = 0.0
    for _ in range(2000):
        w = [sum(M[i][j] * v[j] for j in range(4)) for i in range(4)]
        nrm = math.sqrt(sum(x * x for x in w))
        if nrm < 1e-15:
            break
        w = [x / nrm for x in w]
        new_lam = sum(w[i] * sum(M[i][j] * w[j] for j in range(4)) for i in range(4))
        if abs(new_lam - lam) < 1e-12:
            v, lam = w, new_lam
            break
        v, lam = w, new_lam
    lam_max = lam - shift
    g = sum(sum(x * x for x in p) for p in Pc) + sum(sum(x * x for x in q) for q in Qc)
    val = (g - 2.0 * lam_max) / n
    return math.sqrt(max(val, 0.0)), 1.0


def fingerprint(chains, resids):
    cens = [centroid([chains[c][r] for r in resids]) for c in sorted(chains)]
    return sorted(dist(a, b) for a, b in itertools.combinations(cens, 2))


def main(argv):
    if len(argv) < 2:
        print(__doc__)
        return 2
    stride = 1
    args = []
    i = 0
    while i < len(argv):
        if argv[i] == "--stride":
            stride = int(argv[i + 1])
            i += 2
            continue
        args.append(argv[i])
        i += 1
    argv = args
    if len(argv) < 2:
        print(__doc__)
        return 2
    ref_path, models = argv[0], argv[1:]
    ref = read_ca(ref_path)
    if len(ref) != 4:
        print("ERROR: reference has %d chains, expected 4" % len(ref))
        return 1

    first = read_ca(models[0])
    common = set.intersection(*[set(v) for v in ref.values()],
                              *[set(v) for v in first.values()])
    resids = sorted(common)[::stride]
    if len(resids) < 50:
        print("ERROR: only %d residues shared between reference and model" % len(resids))
        return 1
    print("# reference  %s (chains %s)" % (ref_path, ",".join(sorted(ref))))
    print("# comparing on %d residues shared by both: %d-%d (stride %d)"
          % (len(resids), resids[0], resids[-1], stride))
    print("# all 24 chain assignments tried per model; best reported")

    ref_keys = sorted(ref)
    Q = [ref[c][r] for c in ref_keys for r in resids]
    ref_fp = fingerprint(ref, resids)
    print("# reference inter-domain centroid distances (sorted): %s"
          % " ".join("%.1f" % x for x in ref_fp))
    print()
    print("model\tarrangement_rmsd_A\tfingerprint_dev_A\tbest_chain_map")

    rows = []
    for mp in models:
        mod = read_ca(mp)
        if len(mod) != 4:
            print("%s\tSKIPPED (%d chains)" % (os.path.basename(mp), len(mod)))
            continue
        mod_keys = sorted(mod)
        best = None
        for perm in itertools.permutations(mod_keys):
            P = [mod[c][r] for c in perm for r in resids]
            rmsd, det = superpose_rmsd(P, Q)
            if best is None or rmsd < best[0]:
                best = (rmsd, det, perm)
        fp = fingerprint(mod, resids)
        dev = sum(abs(a - b) for a, b in zip(fp, ref_fp)) / len(fp)
        name = os.path.basename(mp).replace(".pdb", "")
        print("%s\t%.2f\t%.2f\t%s"
              % (name, best[0], dev, "".join(best[2]) + "->" + "".join(ref_keys)))
        rows.append((best[0], dev, name))

    if rows:
        rows.sort()
        print()
        print("best model by arrangement RMSD: %s at %.2f A" % (rows[0][2], rows[0][0]))
        print("ensemble spread: %.2f - %.2f A over %d models"
              % (rows[0][0], rows[-1][0], len(rows)))
        print("fingerprint deviation: %.2f - %.2f A"
              % (min(r[1] for r in rows), max(r[1] for r in rows)))
        print()
        print("Read this as a hit only if the RMSD is small in absolute terms. Being the")
        print("best of twenty random arrangements means nothing on its own.")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
