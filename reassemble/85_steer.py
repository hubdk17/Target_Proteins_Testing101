#!/usr/bin/env python3
"""Step 5: steer the placement instead of only filtering it, and measure how
much a weak restraint set actually determines.

Random legal placement gets about 25 A away from p53's known arrangement, and
25x more sampling bought under 3 A, so the sampler needs an objective. The
question is what to put in that objective, because in a real case nobody hands
you the answer.

So this optimises against a DELIBERATELY WEAK target: the six distances between
domain centres, sorted, with no orientation information at all. That is roughly
what an experiment gives you - crosslinks, FRET pairs, a SAXS envelope. The full
reference arrangement is then used only to SCORE the result, never to drive it.
The output answers a question worth knowing beyond p53: how far does a handful
of distance restraints get you?

Two arms, both run by default:

  fingerprint   objective = the six sorted inter-centroid distances only.
                Honest: the kind of information you could really have.
  oracle        objective = the arrangement RMSD itself. Dishonest by design;
                it is the ceiling, telling us how much of the remaining error is
                the optimiser's fault rather than the restraints'.

If the fingerprint arm matches its six numbers well and still lands far from the
reference, the restraints are degenerate and no optimiser rescues them. If it
lands close, the layer can reconstruct from weak data, which is the useful
result.

Hard constraints are kept throughout: no clash with the anchor or between
copies, and every junction gap inside the fully extended linker length.

  python3 reassemble/85_steer.py <config.json> [outdir]

Stdlib only, CPU only, deterministic for a given seed.
"""
import itertools
import json
import math
import os
import random
import sys

R0, NU, GCL = 1.927, 0.598, 0.28
MAX_BOND = 3.8


def saw_quantile(frac, n_bonds, steps=1200):
    """The span below which `frac` of a disordered chain's end-to-end distances lie."""
    R = R0 * (n_bonds ** NU)
    delta = 1.0 / (1.0 - NU)
    top = 4.0 * R
    xs = [top * i / steps for i in range(1, steps + 1)]
    ps = [(x / R) ** (2.0 + GCL) * math.exp(-((x / R) ** delta)) for x in xs]
    tot = sum(ps)
    acc = 0.0
    for x, p in zip(xs, ps):
        acc += p / tot
        if acc >= frac:
            return x
    return top


def saw_percentile(r, n_bonds, steps=600):
    """Where a span sits in the end-to-end distribution of a disordered chain."""
    R = R0 * (n_bonds ** NU)
    delta = 1.0 / (1.0 - NU)
    top = max(3.0 * R, r * 1.2)
    acc = below = 0.0
    for i in range(1, steps + 1):
        x = top * i / steps
        p = (x / R) ** (2.0 + GCL) * math.exp(-((x / R) ** delta))
        acc += p
        if x <= r:
            below += p
    return 100.0 * below / acc if acc else float("nan")


def dist(a, b):
    return math.sqrt((a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2 + (a[2] - b[2]) ** 2)


def centroid(pts):
    n = len(pts)
    return tuple(sum(p[i] for p in pts) / n for i in range(3))


def read_pdb(path, keep=None, offset=0, chain=None):
    out = {}
    for line in open(path):
        if not line.startswith("ATOM"):
            if line.startswith("ENDMDL"):
                break
            continue
        if line[76:78].strip() == "H":
            continue
        ch = line[21]
        if chain and ch != chain:
            continue
        r = int(line[22:26]) + offset
        if keep and not (keep[0] <= r <= keep[1]):
            continue
        out.setdefault(ch, {}).setdefault(r, []).append(
            (line[12:16].strip(), (float(line[30:38]), float(line[38:46]),
                                   float(line[46:54])), line[17:20]))
    return out


def ca_list(resmap, resids):
    out = []
    for r in resids:
        for n, xyz, _ in resmap[r]:
            if n == "CA":
                out.append(xyz)
    return out


def heavy_list(resmap):
    return [xyz for r in sorted(resmap) for _, xyz, _ in resmap[r]]


def quat_mat(q):
    n = math.sqrt(sum(x * x for x in q)) or 1.0
    x, y, z, w = [v / n for v in q]
    return [[1 - 2 * (y * y + z * z), 2 * (x * y - z * w), 2 * (x * z + y * w)],
            [2 * (x * y + z * w), 1 - 2 * (x * x + z * z), 2 * (y * z - x * w)],
            [2 * (x * z - y * w), 2 * (y * z + x * w), 1 - 2 * (x * x + y * y)]]


def apply_all(pts, R, origin, t):
    out = []
    for p in pts:
        d = (p[0] - origin[0], p[1] - origin[1], p[2] - origin[2])
        out.append((R[0][0] * d[0] + R[0][1] * d[1] + R[0][2] * d[2] + t[0],
                    R[1][0] * d[0] + R[1][1] * d[1] + R[1][2] * d[2] + t[1],
                    R[2][0] * d[0] + R[2][1] * d[1] + R[2][2] * d[2] + t[2]))
    return out


def _inv3(A):
    det = (A[0][0] * (A[1][1] * A[2][2] - A[1][2] * A[2][1])
           - A[0][1] * (A[1][0] * A[2][2] - A[1][2] * A[2][0])
           + A[0][2] * (A[1][0] * A[2][1] - A[1][1] * A[2][0]))
    if abs(det) < 1e-12:
        return None
    inv = [[0.0] * 3 for _ in range(3)]
    for i in range(3):
        for j in range(3):
            m = [[A[r][c] for c in range(3) if c != j] for r in range(3) if r != i]
            inv[j][i] = (m[0][0] * m[1][1] - m[0][1] * m[1][0]) * ((-1) ** (i + j)) / det
    return inv


def superpose_rmsd(P, Q):
    """RMSD after optimal superposition, Horn's quaternion method (a proper
    rotation by construction - a polar decomposition silently returns
    reflections, which flatter the fit)."""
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
    shift = max(sum(abs(v) for v in row) for row in N)
    M = [[N[i][j] + (shift if i == j else 0.0) for j in range(4)] for i in range(4)]
    v, lam = [1.0, 0.5, 0.25, 0.125], 0.0
    for _ in range(600):
        w = [sum(M[i][j] * v[j] for j in range(4)) for i in range(4)]
        nr = math.sqrt(sum(x * x for x in w))
        if nr < 1e-15:
            break
        w = [x / nr for x in w]
        nl = sum(w[i] * sum(M[i][j] * w[j] for j in range(4)) for i in range(4))
        if abs(nl - lam) < 1e-12:
            v, lam = w, nl
            break
        v, lam = w, nl
    g = sum(sum(x * x for x in p) for p in Pc) + sum(sum(x * x for x in q) for q in Qc)
    return math.sqrt(max((g - 2.0 * (lam - shift)) / n, 0.0))


class Grid(object):
    def __init__(self, cell):
        self.cell = float(cell)
        self.g = {}

    def _k(self, p):
        c = self.cell
        return (int(math.floor(p[0] / c)), int(math.floor(p[1] / c)),
                int(math.floor(p[2] / c)))

    def add_all(self, pts):
        for p in pts:
            self.g.setdefault(self._k(p), []).append(p)

    def closer_than(self, pts, cut):
        for p in pts:
            kx, ky, kz = self._k(p)
            for dx in (-1, 0, 1):
                for dy in (-1, 0, 1):
                    for dz in (-1, 0, 1):
                        for q in self.g.get((kx + dx, ky + dy, kz + dz), ()):
                            if dist(p, q) < cut:
                                return True
        return False


def main(argv):
    if not argv:
        print(__doc__)
        return 2
    cfg = json.load(open(argv[0]))
    cfgdir = os.path.dirname(os.path.abspath(argv[0]))
    outdir = argv[1] if len(argv) > 1 else "."
    os.makedirs(outdir, exist_ok=True)

    def resolve(path):
        for c in (path, os.path.join(cfgdir, path),
                  os.path.join(cfgdir, os.path.basename(path)),
                  os.path.join(os.path.dirname(cfgdir), path)):
            if os.path.exists(c):
                return c
        raise SystemExit("ERROR: cannot find %r" % path)

    a, m, j = cfg["anchor"], cfg["mobile"], cfg["junction"]
    st = cfg.get("steer", {})
    rc = cfg["reachability"]
    anchor = read_pdb(resolve(a["file"]), a.get("keep"), a.get("offset", 0))
    mobile = read_pdb(resolve(m["file"]), m.get("keep"), m.get("offset", 0), m.get("chain"))
    ref = read_pdb(resolve(rc["reference"]), rc.get("ref_keep"))
    mob = mobile[list(mobile)[0]]

    chains = sorted(anchor)
    ref_keys = sorted(ref)
    scoring_res = sorted(set.intersection(set(mob), *[set(ref[c]) for c in ref_keys]))
    stride = st.get("stride", 4)
    scoring_res = scoring_res[::stride]
    nb = j["n_bonds"]
    hard_max = MAX_BOND * nb
    clash_cut = cfg.get("clash_cutoff", 3.0)
    rng = random.Random(st.get("seed", 5))

    anchor_heavy = [xyz for c in chains for xyz in heavy_list(anchor[c])]
    anchor_ca_all = [xyz for c in chains for xyz in ca_list(anchor[c], sorted(anchor[c]))]
    anchor_att = {}
    for c in chains:
        for n, xyz, _ in anchor[c][j["to_anchor"]]:
            if n == "CA":
                anchor_att[c] = xyz
    mob_heavy = heavy_list(mob)
    mob_score_ca = ca_list(mob, scoring_res)
    mob_all_ca = ca_list(mob, sorted(mob))
    mob_origin = centroid(mob_all_ca)
    mob_att = [xyz for n, xyz, _ in mob[j["from_mobile"]] if n == "CA"][0]

    mob_score_ca_at_origin = ca_list(mob, scoring_res)
    ref_score = {c: ca_list(ref[c], scoring_res) for c in ref_keys}
    ref_target = [p for c in ref_keys for p in ref_score[c]]
    ref_cen = [centroid(ref_score[c]) for c in ref_keys]
    ref_fp = sorted(dist(p, q) for p, q in itertools.combinations(ref_cen, 2))

    # Crosslink-style restraints, drawn from the reference: specific residue
    # pairs between different domains whose CA-CA distance is within reach of a
    # real crosslinker. Lysines are preferred because that is what DSS and its
    # relatives react with. The restraint VALUES come from the reference, but
    # the reference arrangement itself is never in the objective.
    xmax = st.get("xlink_max", 30.0)
    lys = [r for r in sorted(mob)
           if any(rn == "LYS" for _, _, rn in mob[r])]
    pool_res = lys if len(lys) >= 8 else sorted(mob)
    cand = []
    for ci, cj in itertools.combinations(range(len(ref_keys)), 2):
        a_ch, b_ch = ref_keys[ci], ref_keys[cj]
        for ra in pool_res:
            if ra not in ref[a_ch]:
                continue
            pa = [x for n, x, _ in ref[a_ch][ra] if n == "CA"]
            if not pa:
                continue
            for rb in pool_res:
                if rb not in ref[b_ch]:
                    continue
                pb = [x for n, x, _ in ref[b_ch][rb] if n == "CA"]
                if not pb:
                    continue
                d = dist(pa[0], pb[0])
                if d <= xmax:
                    cand.append((a_ch, ra, b_ch, rb, d))
    rng_x = random.Random(st.get("xlink_seed", 3))
    rng_x.shuffle(cand)
    xl_res = [r for r in pool_res if any(n == "CA" for n, _, _ in mob[r])]
    mob_xl_ca = ca_list(mob, xl_res)

    print("anchor chains %s; mobile residues %d-%d; scoring on %d residues (stride %d)"
          % (",".join(chains), min(mob), max(mob), len(scoring_res), stride))
    print("target fingerprint (six sorted inter-domain centroid distances):")
    print("  " + "  ".join("%.1f" % x for x in ref_fp))
    print("linker %d bonds, fully extended %.1f A; clash cutoff %.1f A"
          % (nb, hard_max, clash_cut))
    r90 = saw_quantile(0.90, nb)
    gap_w = st.get("gap_penalty", 1.0)
    print("linker plausibility: spans beyond %.1f A (90th percentile) cost %.1f per A"
          % (r90, gap_w))
    print("crosslink pool: %d residue pairs within %.0f A in the reference%s"
          % (len(cand), xmax, " (lysines only)" if pool_res is lys else ""))
    print()

    # The floor: how good could ANY arrangement be? Place one copy of the domain
    # optimally on each reference chain. That is the best this layer could ever
    # score, and it is limited only by how well our domain model matches the
    # crystal. 84_reachability.py separately showed such an arrangement is
    # compatible with the anchor, so the floor is achievable, not hypothetical.
    floor = [superpose_rmsd(mob_score_ca_at_origin, ref_score[c]) for c in ref_keys]
    print("FLOOR: our domain model fits the reference chains at %s A"
          % " ".join("%.2f" % x for x in floor))
    print("  -> an ideal arrangement scores about %.1f A. Any arm that lands far above"
          % (sum(floor) / len(floor)))
    print("     this is limited by the OPTIMISER, not by its restraints. Read the arms")
    print("     against this number first.")
    print()

    base_grid = Grid(max(clash_cut, 3.0) * 1.3)
    base_grid.add_all(anchor_heavy)

    # During the search, clashes are tested on CA atoms with a wider cutoff.
    # That is a proxy, so every arrangement that survives is re-checked on all
    # heavy atoms at the end; the report states the true closest approach.
    ca_cut = st.get("ca_cut", 6.0)

    def build(params, full=False):
        """params: one (quaternion, translation) per chain. None if illegal."""
        score_ca, cens, gaps, heavies, xl_ca = {}, [], [], {}, {}
        grid = Grid(ca_cut * 1.2)
        grid.add_all(anchor_ca_all)
        for idx, c in enumerate(chains):
            q, t = params[idx]
            R = quat_mat(q)
            cas = apply_all(mob_all_ca, R, mob_origin, t)
            if grid.closer_than(cas, ca_cut):
                return None
            g = dist(apply_all([mob_att], R, mob_origin, t)[0], anchor_att[c])
            if g > hard_max:
                return None
            gaps.append(g)
            sc = apply_all(mob_score_ca, R, mob_origin, t)
            score_ca[c] = sc
            cens.append(centroid(sc))
            xl_ca[c] = dict(zip(xl_res, apply_all(mob_xl_ca, R, mob_origin, t)))
            grid.add_all(cas)
            if full:
                heavies[c] = apply_all(mob_heavy, R, mob_origin, t)
        if full:
            hg = Grid(max(clash_cut, 3.0) * 1.3)
            hg.add_all(anchor_heavy)
            worst = 1e9
            for c in chains:
                for p in heavies[c]:
                    kx, ky, kz = hg._k(p)
                    for dx in (-1, 0, 1):
                        for dy in (-1, 0, 1):
                            for dz in (-1, 0, 1):
                                for qp in hg.g.get((kx + dx, ky + dy, kz + dz), ()):
                                    d = dist(p, qp)
                                    if d < worst:
                                        worst = d
                hg.add_all(heavies[c])
            return score_ca, cens, gaps, (worst if worst < 1e8 else None), xl_ca
        return score_ca, cens, gaps, xl_ca

    def gap_cost(gaps):
        return gap_w * sum(max(0.0, g - r90) for g in gaps) / len(gaps)

    def xl_cost(ca_by_chain, restraints):
        """Mean absolute restraint violation, under the best copy labelling.

        A crosslink on a homotetramer cannot tell the copies apart, so the best
        assignment is used rather than assuming we know which copy is which.
        """
        best = None
        for pm in itertools.permutations(chains):
            mapping = dict(zip(ref_keys, pm))
            tot = 0.0
            for a_ch, ra, b_ch, rb, d0 in restraints:
                pa = ca_by_chain[mapping[a_ch]].get(ra)
                pb = ca_by_chain[mapping[b_ch]].get(rb)
                if pa is None or pb is None:
                    return None
                tot += abs(dist(pa, pb) - d0)
            v = tot / len(restraints)
            if best is None or v < best:
                best = v
        return best

    def fp_cost(cens):
        fp = sorted(dist(p, q) for p, q in itertools.combinations(cens, 2))
        return sum(abs(x - y) for x, y in zip(fp, ref_fp)) / len(fp)

    def arrangement_rmsd(score_ca, perm=None):
        """RMSD to the reference. With perm given, only that chain assignment is
        tried - used inside the search loop, where re-testing all 24 every step
        made the run 24x slower for no change in the answer."""
        if perm is not None:
            return superpose_rmsd([p for c in perm for p in score_ca[c]], ref_target)
        best, bestp = None, None
        for pm in itertools.permutations(chains):
            r = superpose_rmsd([p for c in pm for p in score_ca[c]], ref_target)
            if best is None or r < best:
                best, bestp = r, pm
        return best

    def random_start(tries_per_chain=400):
        """Place the copies one at a time, each against what is already down.

        Drawing all four at once and hoping they are jointly legal succeeds
        about once in a thousand attempts, which left the first arm of this
        script finding no starting point at all. Incremental placement is the
        same distribution, found reliably.
        """
        grid = Grid(base_grid.cell)
        grid.g = dict((k, list(v)) for k, v in base_grid.g.items())
        params = []
        for c in chains:
            got = None
            for _ in range(tries_per_chain):
                q = [rng.gauss(0, 1) for _ in range(4)]
                u = [rng.gauss(0, 1) for _ in range(3)]
                n = math.sqrt(sum(x * x for x in u)) or 1.0
                r = rng.uniform(8.0, 45.0)
                t = tuple(anchor_att[c][i] + r * u[i] / n for i in range(3))
                R = quat_mat(q)
                heavy = apply_all(mob_heavy, R, mob_origin, t)
                if grid.closer_than(heavy, clash_cut):
                    continue
                if dist(apply_all([mob_att], R, mob_origin, t)[0], anchor_att[c]) > hard_max:
                    continue
                got = (q, t, heavy)
                break
            if got is None:
                return None
            params.append((got[0], got[1]))
            grid.add_all(got[2])
        return params

    def cost_of(mode, sc, cens, gaps, xlc, perm, restraints):
        gp = gap_cost(gaps)
        if mode == "fingerprint":
            return fp_cost(cens) + gp
        if mode == "oracle":
            return arrangement_rmsd(sc, perm) + gp
        v = xl_cost(xlc, restraints)
        return None if v is None else v + gp

    def run(mode, restarts, steps, restraints=None):
        best = None
        for _ in range(restarts):
            params = random_start()
            built = build(params) if params else None
            if built is None:
                continue
            start_chk = build(params, full=True)
            if start_chk is not None and start_chk[3] is not None and start_chk[3] < clash_cut:
                continue
            sc, cens, gaps, xlc = built
            perm = None
            if mode == "oracle":
                best_r, perm = None, None
                for pm in itertools.permutations(chains):
                    r = superpose_rmsd([p for c in pm for p in sc[c]], ref_target)
                    if best_r is None or r < best_r:
                        best_r, perm = r, pm
            cur = cost_of(mode, sc, cens, gaps, xlc, perm, restraints)
            if cur is None:
                continue
            step_t, step_q = 5.0, 0.3
            for it in range(steps):
                k = rng.randrange(len(chains))
                q, t = params[k]
                cand = list(params)
                cand[k] = ([q[i] + rng.gauss(0, step_q) for i in range(4)],
                           tuple(t[i] + rng.gauss(0, step_t) for i in range(3)))
                nb_built = build(cand)
                if nb_built is None:
                    continue
                sc2, cens2, gaps2, xlc2 = nb_built
                val = cost_of(mode, sc2, cens2, gaps2, xlc2, perm, restraints)
                if val is None:
                    continue
                if val < cur:
                    # The CA test is only a proxy - two CA atoms 6 A apart can
                    # still have overlapping side chains. So any move that would
                    # be accepted is re-checked on all heavy atoms first, which
                    # keeps the final arrangement genuinely clash-free instead
                    # of discovering at the end that it never was.
                    chk = build(cand, full=True)
                    if chk is None or (chk[3] is not None and chk[3] < clash_cut):
                        continue
                    params, cur, sc, cens, gaps = cand, val, sc2, cens2, gaps2
                if it and it % max(steps // 6, 1) == 0:
                    step_t *= 0.7
                    step_q *= 0.7
            rmsd = arrangement_rmsd(sc)
            fpc = fp_cost(cens)
            if best is None or cur < best[0]:
                best = (cur, rmsd, fpc, max(gaps), params)
        return best

    arms = [("fingerprint", st.get("restarts", 8), None)]
    for k in st.get("xlink_counts", [2, 4, 8, 16]):
        if len(cand) >= k:
            arms.append(("xlink", st.get("restarts", 8), cand[:k]))
    arms.append(("oracle", st.get("oracle_restarts", 8), None))

    results = {}
    for mode, restarts, restraints in arms:
        label = mode if restraints is None else "%s x%d" % (mode, len(restraints))
        print("=== steering on: %s ===" % label)
        r = run(mode, restarts, st.get("steps", 400), restraints)
        if r is None:
            print("  no legal starting arrangement found\n")
            continue
        cur, rmsd, fpc, worst_gap, bp = r
        chk = build(bp, full=True)
        clearance = chk[3] if chk else None
        print("  fingerprint deviation  %.2f A   (random-ensemble floor was 10.9 A)" % fpc)
        print("  arrangement RMSD       %.2f A   (best of 500 random was 24.76 A)" % rmsd)
        print("  worst junction gap     %.1f A   (%.0fth percentile, extended limit %.1f A)"
              % (worst_gap, saw_percentile(worst_gap, nb), hard_max))
        print("  closest heavy-atom approach %s"
              % ("%.2f A" % clearance if clearance else "beyond the search radius"))
        print()
        results[label] = (fpc, rmsd)

    print("SUMMARY - arrangement RMSD against the reference (never in any objective")
    print("except the oracle arm), lower is better:")
    print("  %-18s %s" % ("restraint set", "arrangement RMSD (A)"))
    print("  %-18s %.2f" % ("ideal (floor)", sum(floor) / len(floor)))
    print("  %-18s %.2f" % ("none (500 random)", 24.76))
    for label in results:
        print("  %-18s %.2f" % (label, results[label][1]))
    print()

    if "fingerprint" in results and "oracle" in results:
        fp_rmsd = results["fingerprint"][1]
        or_rmsd = results["oracle"][1]
        print("WHAT THIS SAYS")
        print("  Steering on six distances alone reaches %.1f A." % fp_rmsd)
        print("  Steering on the answer itself reaches %.1f A." % or_rmsd)
        if fp_rmsd - or_rmsd > 5.0:
            print("  The gap between them is the information the six distances do NOT carry:")
            print("  they are degenerate, and a better optimiser will not close it. More")
            print("  restraints, or orientation information, is what is missing.")
        else:
            print("  The two arms land close together, so the six distances carry most of")
            print("  what the arrangement needs and the remaining error is the optimiser's.")
        print()
        print("  Caveat to read with this: the objective enforces only the HARD linker")
        print("  limit, not plausibility, so a winning arrangement can leave a linker")
        print("  near fully extended. Check the percentile above before believing a pose.")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
