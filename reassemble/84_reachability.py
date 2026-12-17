#!/usr/bin/env python3
"""Step 4 of the reassembly layer: is a known arrangement reachable at all?

The placement layer samples arrangements that are legal. The comparison step
(83) showed that random legal placement lands about 28 A away from the one p53
arrangement we know is real. Before teaching the sampler to steer towards that
arrangement, there is a prior question: can it be reached?

Concretely for p53: the four DNA-binding domains, in the arrangement they adopt
on DNA (PDB 3KMD), form a ring with a central opening of roughly 9 A. The
oligomerisation core is much larger than that, so it cannot sit inside the ring
and has to sit outside it. Can it sit outside it without clashing, while all
four linkers still reach?

This docks one rigid body (the oligomerisation core) against another (the fixed
reference arrangement) over its six degrees of freedom, minimising the WORST
junction gap subject to no clash. The answer is a number with a meaning:

  worst_gap    the longest distance any of the four linkers must span in the
               best clash-free placement found
  percentile   where that distance sits in the end-to-end distribution of a
               disordered chain of that length. Under ~90 means comfortable;
               near 100 means the linker would have to be near fully extended
               in all four copies at once, which is possible but costly.

A clash-free placement with comfortable gaps means the real arrangement is
inside the space the sampler explores, so the sampler needs an objective, not a
redesign. No clash-free placement means the anchor or the one-rigid-arrangement
assumption is wrong, which is the more interesting answer.

Search: random restarts plus hill climbing, on CA atoms through a precomputed
occupancy grid; the best pose is then re-checked exactly on all heavy atoms.
Deterministic for a given seed. Stdlib only, CPU only.

  python3 reassemble/84_reachability.py <config.json> [outdir]
"""
import itertools
import json
import math
import os
import random
import sys

R0, NU, GCL = 1.927, 0.598, 0.28
MAX_BOND = 3.8


def saw_percentile(r, n_bonds, steps=800):
    R = R0 * (n_bonds ** NU)
    delta = 1.0 / (1.0 - NU)
    top = max(3.0 * R, r * 1.2)
    acc, below = 0.0, 0.0
    for i in range(1, steps + 1):
        x = top * i / steps
        p = (x / R) ** (2.0 + GCL) * math.exp(-((x / R) ** delta))
        acc += p
        if x <= r:
            below += p
    return 100.0 * below / acc if acc else float("nan")


def read_pdb(path, keep=None, offset=0, chains=None):
    out = {}
    for line in open(path):
        if not line.startswith("ATOM"):
            if line.startswith("ENDMDL"):
                break
            continue
        if line[76:78].strip() == "H":
            continue
        ch = line[21]
        if chains and ch not in chains:
            continue
        r = int(line[22:26]) + offset
        if keep and not (keep[0] <= r <= keep[1]):
            continue
        xyz = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
        out.setdefault(ch, {}).setdefault(r, []).append((line[12:16].strip(), xyz, line[17:20]))
    return out


def atoms_of(d):
    return [xyz for res in d.values() for ats in res.values() for _, xyz, _rn in ats]


def ca_of(d):
    out = []
    for res in d.values():
        for ats in res.values():
            for n, xyz, _rn in ats:
                if n == "CA":
                    out.append(xyz)
    return out


def att_of(d, resnum):
    pts = {}
    for ch, res in d.items():
        if resnum not in res:
            raise SystemExit("ERROR: chain %s has no residue %d" % (ch, resnum))
        for n, xyz, _rn in res[resnum]:
            if n == "CA":
                pts[ch] = xyz
    return pts


def dist(a, b):
    return math.sqrt((a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2 + (a[2] - b[2]) ** 2)


def centroid(pts):
    n = len(pts)
    return tuple(sum(p[i] for p in pts) / n for i in range(3))


class Occupancy(object):
    """Cells within `reach` of any given point, for O(1) clash tests.

    A cell is marked from its CENTRE, so a point anywhere in an unmarked cell
    could still be up to half a cell diagonal closer to an atom than `reach`.
    With conservative=True the marked region is grown by that half diagonal, so
    the test can only ever over-report a clash, never miss one: a pose that
    passes the grid is then guaranteed to pass an exact distance check.
    """

    def __init__(self, pts, reach, cell=1.5, conservative=False):
        self.cell = float(cell)
        if conservative:
            reach = reach + 0.5 * math.sqrt(3.0) * self.cell
        self.on = set()
        k = int(math.ceil(reach / self.cell))
        r2 = reach * reach
        for p in pts:
            bx, by, bz = (int(math.floor(p[i] / self.cell)) for i in range(3))
            for dx in range(-k, k + 1):
                for dy in range(-k, k + 1):
                    for dz in range(-k, k + 1):
                        cx = (bx + dx + 0.5) * self.cell
                        cy = (by + dy + 0.5) * self.cell
                        cz = (bz + dz + 0.5) * self.cell
                        if (cx - p[0]) ** 2 + (cy - p[1]) ** 2 + (cz - p[2]) ** 2 <= r2:
                            self.on.add((bx + dx, by + dy, bz + dz))

    def hit(self, p):
        c = self.cell
        return (int(math.floor(p[0] / c)), int(math.floor(p[1] / c)),
                int(math.floor(p[2] / c))) in self.on

    def any_hit(self, pts):
        for p in pts:
            if self.hit(p):
                return True
        return False

    def n_hits(self, pts):
        return sum(1 for p in pts if self.hit(p))


def quat_to_mat(q):
    n = math.sqrt(sum(x * x for x in q)) or 1.0
    x, y, z, w = [v / n for v in q]
    return [[1 - 2 * (y * y + z * z), 2 * (x * y - z * w), 2 * (x * z + y * w)],
            [2 * (x * y + z * w), 1 - 2 * (x * x + z * z), 2 * (y * z - x * w)],
            [2 * (x * z - y * w), 2 * (y * z + x * w), 1 - 2 * (x * x + y * y)]]


def transform(pts, R, origin, t):
    out = []
    for p in pts:
        d = (p[0] - origin[0], p[1] - origin[1], p[2] - origin[2])
        out.append((R[0][0] * d[0] + R[0][1] * d[1] + R[0][2] * d[2] + t[0],
                    R[1][0] * d[0] + R[1][1] * d[1] + R[1][2] * d[2] + t[1],
                    R[2][0] * d[0] + R[2][1] * d[1] + R[2][2] * d[2] + t[2]))
    return out


def main(argv):
    if not argv:
        print(__doc__)
        return 2
    cfg = json.load(open(argv[0]))
    cfgdir = os.path.dirname(os.path.abspath(argv[0]))

    def resolve(path):
        for cand in (path, os.path.join(cfgdir, path),
                     os.path.join(cfgdir, os.path.basename(path)),
                     os.path.join(os.path.dirname(cfgdir), path)):
            if os.path.exists(cand):
                return cand
        raise SystemExit("ERROR: cannot find %r" % path)

    rc = cfg["reachability"]
    a = cfg["anchor"]
    ref = read_pdb(resolve(rc["reference"]), keep=rc.get("ref_keep"))
    anc = read_pdb(resolve(a["file"]), keep=a.get("keep"), offset=a.get("offset", 0))
    if len(ref) != len(anc):
        print("ERROR: reference has %d chains, anchor %d" % (len(ref), len(anc)))
        return 1

    ref_att = att_of(ref, rc["ref_attach"])
    anc_att = att_of(anc, rc["anchor_attach"])
    nb = rc["n_bonds"]
    hard_max = MAX_BOND * nb
    clash_ca = rc.get("clash_ca", 4.5)
    clash_heavy = rc.get("clash_heavy", 3.0)
    restarts = rc.get("restarts", 200)
    steps = rc.get("steps", 2000)
    rng = random.Random(rc.get("seed", 11))

    ref_ca = ca_of(ref)
    ref_heavy = atoms_of(ref)
    anc_ca = ca_of(anc)
    anc_heavy = atoms_of(anc)
    anc_origin = centroid(anc_ca)
    ref_centre = centroid(ref_ca)
    ref_keys, anc_keys = sorted(ref), sorted(anc)

    print("reference %s: chains %s, %d CA, attach residue %d"
          % (os.path.basename(resolve(rc["reference"])), ",".join(ref_keys),
             len(ref_ca), rc["ref_attach"]))
    print("anchor    %s: chains %s, %d CA, attach residue %d"
          % (os.path.basename(resolve(a["file"])), ",".join(anc_keys),
             len(anc_ca), rc["anchor_attach"]))
    print("linker %d peptide bonds: fully extended %.1f A, disordered-chain mean %.1f A"
          % (nb, hard_max, R0 * (nb ** NU)))
    print("clash: CA %.1f A during search, heavy atoms %.1f A on the final pose"
          % (clash_ca, clash_heavy))
    print("search: %d restarts x %d steps, seed %d\n" % (restarts, steps, rc.get("seed", 11)))

    # Two grids. The CA grid is a cheap first reject; it is NOT sufficient on
    # its own, because two CA atoms 7 A apart can still have their side chains
    # overlapping (a lysine reaches ~6 A from its own CA). So every pose that
    # survives the CA test is then tested on all heavy atoms.
    occ = Occupancy(ref_ca, clash_ca)
    occ_heavy = Occupancy(ref_heavy, clash_heavy, conservative=True)
    print("occupancy grids: %d cells from %d reference CA (%.1f A), %d cells from %d heavy atoms (%.1f A)\n"
          % (len(occ.on), len(ref_ca), clash_ca, len(occ_heavy.on), len(ref_heavy), clash_heavy))

    anc_att_list = [anc_att[c] for c in anc_keys]
    pairings = list(itertools.permutations(range(len(ref_keys))))

    def score(att_now, ca_now, heavy_fn):
        """Worst junction gap under the best chain pairing, or None if clashing."""
        if occ.any_hit(ca_now):
            return None, None
        if occ_heavy.any_hit(heavy_fn()):
            return None, None
        best, bestp = None, None
        for perm in pairings:
            worst = max(dist(att_now[i], ref_att[ref_keys[perm[i]]])
                        for i in range(len(att_now)))
            if best is None or worst < best:
                best, bestp = worst, perm
        return best, bestp

    overall = None
    for _ in range(restarts):
        # start somewhere outside the reference, pointing randomly
        rad = rng.uniform(25.0, 80.0)
        u = [rng.gauss(0, 1) for _ in range(3)]
        n = math.sqrt(sum(x * x for x in u)) or 1.0
        t = tuple(ref_centre[i] + rad * u[i] / n for i in range(3))
        q = [rng.gauss(0, 1) for _ in range(4)]
        cur = None
        step_t, step_q = 6.0, 0.35
        for it in range(steps):
            if cur is None:
                qq, tt = q, t
            else:
                qq = [q[i] + rng.gauss(0, step_q) for i in range(4)]
                tt = tuple(t[i] + rng.gauss(0, step_t) for i in range(3))
            R = quat_to_mat(qq)
            ca_now = transform(anc_ca, R, anc_origin, tt)
            att_now = transform(anc_att_list, R, anc_origin, tt)
            s, perm = score(att_now, ca_now,
                            lambda: transform(anc_heavy, R, anc_origin, tt))
            if s is not None and (cur is None or s < cur):
                cur, q, t, curperm = s, qq, tt, perm
            if it and it % max(steps // 8, 1) == 0:
                step_t *= 0.7
                step_q *= 0.7
        if cur is not None and (overall is None or cur < overall[0]):
            overall = (cur, q, t, curperm)

    if overall is None:
        print("NO clash-free placement found in %d restarts." % restarts)
        print("That is a result: with this anchor, the reference arrangement cannot be")
        print("assembled as two rigid bodies. Either the anchor is wrong, or there is no")
        print("single rigid full-length arrangement to reconstruct.")
        return 3

    worst, q, t, perm = overall
    R = quat_to_mat(q)
    heavy_now = transform(anc_heavy, R, anc_origin, t)
    # exact heavy-atom check on the winning pose
    cell = 4.0
    grid = {}
    for p in ref_heavy:
        grid.setdefault((int(math.floor(p[0] / cell)), int(math.floor(p[1] / cell)),
                         int(math.floor(p[2] / cell))), []).append(p)
    mind = 1e9
    for p in heavy_now:
        kx, ky, kz = (int(math.floor(p[i] / cell)) for i in range(3))
        for dx in (-1, 0, 1):
            for dy in (-1, 0, 1):
                for dz in (-1, 0, 1):
                    for qp in grid.get((kx + dx, ky + dy, kz + dz), ()):
                        d = dist(p, qp)
                        if d < mind:
                            mind = d
    att_now = transform(anc_att_list, R, anc_origin, t)
    gaps = [(anc_keys[i], ref_keys[perm[i]], dist(att_now[i], ref_att[ref_keys[perm[i]]]))
            for i in range(len(att_now))]

    print("BEST CLASH-FREE PLACEMENT")
    print("  worst junction gap %.1f A  (%.0fth percentile for a %d-bond disordered linker)"
          % (worst, saw_percentile(worst, nb), nb))
    print("  closest heavy-atom approach between the two bodies: %.2f A%s"
          % (mind, "" if mind >= clash_heavy else "  <-- BELOW CUTOFF, pose is not valid"))
    print("  per junction:")
    for ac, rcch, g in gaps:
        print("    anchor %s res %d -> reference %s res %d : %5.1f A  (%.0fth pct)"
              % (ac, rc["anchor_attach"], rcch, rc["ref_attach"], g, saw_percentile(g, nb)))
    print()
    if mind < clash_heavy:
        print("VERDICT: the CA-level search found a pose that fails the heavy-atom check.")
        print("Tighten clash_ca and run again before drawing any conclusion.")
        return 4
    pct = saw_percentile(worst, nb)
    if pct < 90:
        print("VERDICT: REACHABLE and comfortable. The known arrangement is legal under")
        print("our own constraints, so what the layer needs is a way to FIND it. Measured")
        print("afterwards (85_steer.py): the objectives hold this arrangement once started")
        print("there, but random starts land 15-25 A away - the missing piece is a starting")
        print("placement, which is what this pose provides.")
    elif worst <= hard_max:
        print("VERDICT: reachable but STRAINED - the worst linker sits at the %.0fth" % pct)
        print("percentile, so all four would be near-extended at once. Possible, not free.")
    else:
        print("VERDICT: NOT reachable - the worst gap exceeds the fully extended length.")

    outdir = argv[1] if len(argv) > 1 else cfg.get("outdir", ".")
    os.makedirs(outdir, exist_ok=True)
    path = os.path.join(outdir, "reachability_pose.pdb")
    with open(path, "w") as fh:
        fh.write("REMARK 220 anchor docked against the reference arrangement\n")
        fh.write("REMARK 220 worst junction gap %.1f A, closest approach %.2f A\n" % (worst, mind))
        fh.write("REMARK 220 the reference chains are NOT written; load 3KMD alongside\n")
        i = 0
        k = 0
        for ch in anc_keys:
            for r in sorted(anc[ch]):
                for nm, _xyz, rn in anc[ch][r]:
                    p = heavy_now[k]
                    k += 1
                    i += 1
                    fh.write("ATOM  %5d  %-3s %3s %s%4d    %8.3f%8.3f%8.3f  1.00  0.00\n"
                             % (i, nm[:3], rn, ch, r, p[0], p[1], p[2]))
            i += 1
            fh.write("TER   %5d\n" % i)
        fh.write("END\n")
    print("\npose written: %s" % path)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
