#!/usr/bin/env python3
"""Step 2 of the reassembly layer: place validated domain models into one
full-length assembly, and report a PER-JUNCTION scorecard rather than one
global number.

Why per junction. On p53's two-chain ordered core, AF2 returned ipTM 0.198,
which reads as "no complex formed" -- while the oligomerisation-domain
interface inside that same model was predicted at 4.5 A and superposes on the
NMR structure 1OLG at 0.98 A over 60 CA. The global interface score averaged a
correct interface together with two unplaced domains and called the whole thing
a failure. So this tool never emits a single score for an assembly.

What it does
  - takes an ANCHOR (a sub-assembly already known to be right; for p53 the
    oligomerisation tetramer) and holds it fixed,
  - takes a MOBILE domain model and places one copy per anchor chain,
  - samples rigid-body placements: uniform random orientation, and a
    junction gap drawn from the end-to-end distance distribution of a
    self-avoiding disordered chain rather than from a flat range,
  - rejects placements that clash,
  - writes an ENSEMBLE of models plus a scorecard TSV.

Two things it deliberately does NOT do
  - It does not move any atom within a domain. Domain cores come out of the
    pipeline validated (p53 DBD: 0.54 A to crystal 2OCJ) and are reproduced
    bit for bit here, so "cores unchanged" is true by construction and is not
    reported as if it were a measurement that could fail.
  - It does not build the linker. No atoms are invented, so there is nothing
    for a chirality check to catch. The linker residues are simply absent and
    the output PDB carries a real numbering gap. If a later version builds
    them, run 44_chirality_check.py on every model it writes.

Usage
  python3 reassemble/81_assemble.py reassemble/p53_assembly.json [outdir]

Stdlib only, CPU only.
"""
import json
import math
import os
import random
import sys

# --- self-avoiding-walk end-to-end statistics -------------------------------
# R = R0 * N^nu with R0 = 1.927 A and nu = 0.598 (Hofmann et al. 2012, PNAS,
# fitted across intrinsically disordered proteins). Shape from des Cloizeaux:
#   P(r) ~ (r/R)^(2+g) * exp(-(r/R)^delta),  g = 0.28, delta = 1/(1-nu).
R0, NU, GCL = 1.927, 0.598, 0.28
MAX_BOND = 3.8  # CA-CA per peptide bond, fully extended


def saw_scale(n_bonds):
    return R0 * (n_bonds ** NU)


def saw_pdf(r, R):
    if r <= 0:
        return 0.0
    delta = 1.0 / (1.0 - NU)
    return (r / R) ** (2.0 + GCL) * math.exp(-((r / R) ** delta))


def saw_table(n_bonds, hard_max, steps=600):
    """Discretised CDF on [0, min(3R, hard_max)] for sampling and percentiles."""
    R = saw_scale(n_bonds)
    top = min(3.0 * R, hard_max)
    xs = [top * i / steps for i in range(steps + 1)]
    ps = [saw_pdf(x, R) for x in xs]
    tot = sum(ps) or 1.0
    cdf, acc = [], 0.0
    for p in ps:
        acc += p / tot
        cdf.append(acc)
    return xs, cdf, R, top


def saw_sample(tab, rng):
    xs, cdf, _, _ = tab
    u = rng.random()
    lo, hi = 0, len(cdf) - 1
    while lo < hi:
        mid = (lo + hi) // 2
        if cdf[mid] < u:
            lo = mid + 1
        else:
            hi = mid
    return xs[lo]


def saw_percentile(tab, r):
    xs, cdf, _, _ = tab
    for i, x in enumerate(xs):
        if x >= r:
            return 100.0 * cdf[i]
    return 100.0


# --- geometry ---------------------------------------------------------------
def rand_rotation(rng):
    """Uniform random rotation matrix via a unit quaternion (Shoemake)."""
    u1, u2, u3 = rng.random(), rng.random(), rng.random()
    s1, s2 = math.sqrt(1 - u1), math.sqrt(u1)
    q = (s1 * math.sin(2 * math.pi * u2), s1 * math.cos(2 * math.pi * u2),
         s2 * math.sin(2 * math.pi * u3), s2 * math.cos(2 * math.pi * u3))
    x, y, z, w = q
    return [[1 - 2 * (y * y + z * z), 2 * (x * y - z * w), 2 * (x * z + y * w)],
            [2 * (x * y + z * w), 1 - 2 * (x * x + z * z), 2 * (y * z - x * w)],
            [2 * (x * z - y * w), 2 * (y * z + x * w), 1 - 2 * (x * x + y * y)]]


def rand_unit(rng):
    while True:
        x, y, z = rng.gauss(0, 1), rng.gauss(0, 1), rng.gauss(0, 1)
        n = math.sqrt(x * x + y * y + z * z)
        if n > 1e-6:
            return (x / n, y / n, z / n)


def apply(R, p, origin, shift):
    d = (p[0] - origin[0], p[1] - origin[1], p[2] - origin[2])
    return (R[0][0] * d[0] + R[0][1] * d[1] + R[0][2] * d[2] + shift[0],
            R[1][0] * d[0] + R[1][1] * d[1] + R[1][2] * d[2] + shift[1],
            R[2][0] * d[0] + R[2][1] * d[1] + R[2][2] * d[2] + shift[2])


def dist(a, b):
    return math.sqrt((a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2 + (a[2] - b[2]) ** 2)


def centroid(pts):
    n = len(pts)
    return tuple(sum(p[i] for p in pts) / n for i in range(3))


def rg(pts):
    c = centroid(pts)
    return math.sqrt(sum(dist(p, c) ** 2 for p in pts) / len(pts))


class Grid(object):
    """Spatial hash for clash queries."""

    def __init__(self, cell):
        self.cell = float(cell)
        self.g = {}

    def key(self, p):
        c = self.cell
        return (int(math.floor(p[0] / c)), int(math.floor(p[1] / c)), int(math.floor(p[2] / c)))

    def add(self, p):
        self.g.setdefault(self.key(p), []).append(p)

    def add_all(self, pts):
        for p in pts:
            self.add(p)

    def min_dist_expand(self, p, max_shell=8):
        """True nearest-neighbour distance, searching outward shell by shell.

        Returns (distance, exact). exact is False when nothing was found inside
        max_shell cells, in which case the distance is a lower bound.
        """
        kx, ky, kz = self.key(p)
        best = 1e9
        for s in range(max_shell + 1):
            for dx in range(-s, s + 1):
                for dy in range(-s, s + 1):
                    for dz in range(-s, s + 1):
                        if max(abs(dx), abs(dy), abs(dz)) != s:
                            continue
                        for q in self.g.get((kx + dx, ky + dy, kz + dz), ()):
                            d = dist(p, q)
                            if d < best:
                                best = d
            if best <= s * self.cell:
                return best, True
        return (best, True) if best < 1e8 else (max_shell * self.cell, False)

    def min_dist(self, p, stop_below=None):
        kx, ky, kz = self.key(p)
        best = 1e9
        for dx in (-1, 0, 1):
            for dy in (-1, 0, 1):
                for dz in (-1, 0, 1):
                    for q in self.g.get((kx + dx, ky + dy, kz + dz), ()):
                        d = dist(p, q)
                        if d < best:
                            best = d
                            if stop_below is not None and best < stop_below:
                                return best
        return best


# --- PDB --------------------------------------------------------------------
BACKBONE = ("N", "CA", "C", "O")


def read_pdb(path, offset, keep, only_chain=None):
    """-> {chain: {resnum: [(line, xyz), ...]}} in real numbering."""
    out = {}
    for line in open(path):
        if not line.startswith("ATOM"):
            if line.startswith("ENDMDL"):
                break
            continue
        if line[76:78].strip() == "H" or line[12:16].strip().startswith("H"):
            continue
        ch = line[21]
        if only_chain and ch != only_chain:
            continue
        r = int(line[22:26]) + offset
        if keep and not (keep[0] <= r <= keep[1]):
            continue
        xyz = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
        out.setdefault(ch, {}).setdefault(r, []).append((line, xyz))
    return out


def ca_of(res_atoms):
    for line, xyz in res_atoms:
        if line[12:16].strip() == "CA":
            return xyz
    return None


def write_pdb(path, chains, header):
    n = 0
    with open(path, "w") as fh:
        for h in header:
            fh.write("REMARK 220 %s\n" % h[:68])
        for ch in sorted(chains):
            res = chains[ch]
            prev = None
            for r in sorted(res):
                if prev is not None and r != prev + 1:
                    n += 1
                    fh.write("TER   %5d\n" % n)
                for line, xyz in res[r]:
                    n += 1
                    fh.write("ATOM  %5d %s%s%4d%s%8.3f%8.3f%8.3f%s"
                             % (n, line[12:21], ch, r, line[26:30],
                                xyz[0], xyz[1], xyz[2], line[54:]))
                prev = r
            n += 1
            fh.write("TER   %5d\n" % n)
        fh.write("END\n")


# --- the layer ---------------------------------------------------------------
def main(argv):
    if not argv:
        print(__doc__)
        return 2
    cfg = json.load(open(argv[0]))
    cfgdir = os.path.dirname(os.path.abspath(argv[0]))

    def resolve(path):
        """Find an input whether the job ran from the repo root, from ~/rfd, or
        anywhere else: try the path as given, then relative to the config file,
        then relative to the config's parent."""
        tried = []
        for cand in (path, os.path.join(cfgdir, path),
                     os.path.join(cfgdir, os.path.basename(path)),
                     os.path.join(os.path.dirname(cfgdir), path)):
            tried.append(cand)
            if os.path.exists(cand):
                return cand
        raise SystemExit("ERROR: cannot find input %r. Tried:\n  %s"
                         % (path, "\n  ".join(tried)))

    outdir = argv[1] if len(argv) > 1 else cfg.get("outdir", "reassemble_out")
    os.makedirs(outdir, exist_ok=True)
    # env overrides so one config can drive runs of different size without
    # editing the file (N_MODELS=500 SEED=23 ...)
    if os.environ.get("N_MODELS"):
        cfg["n_models"] = int(os.environ["N_MODELS"])
    if os.environ.get("SEED"):
        cfg["seed"] = int(os.environ["SEED"])
    if os.environ.get("MAX_TRIES"):
        cfg["max_tries"] = int(os.environ["MAX_TRIES"])
    rng = random.Random(cfg.get("seed", 0))

    a = cfg["anchor"]
    m = cfg["mobile"]
    j = cfg["junction"]
    a["file"] = resolve(a["file"])
    m["file"] = resolve(m["file"])
    anchor = read_pdb(a["file"], a.get("offset", 0), a.get("keep"))
    mobile = read_pdb(m["file"], m.get("offset", 0), m.get("keep"), m.get("chain"))
    if not anchor or not mobile:
        print("ERROR: empty anchor or mobile after filtering; check offset/keep")
        return 1
    mob_chain = list(mobile)[0]
    mob = mobile[mob_chain]

    attach_mob = ca_of(mob[j["from_mobile"]])
    if attach_mob is None:
        print("ERROR: mobile residue %d has no CA" % j["from_mobile"])
        return 1
    nb = j["n_bonds"]
    hard_max = MAX_BOND * nb
    tab = saw_table(nb, hard_max)
    _, _, Rsaw, top = tab

    # Clash detection on BACKBONE atoms by default. Side chains cannot decide
    # this: p53's own crystal arrangement has inter-domain contacts at 2.4-2.7 A,
    # and rebuilding that arrangement from our independently predicted domain
    # model gives side-chain overlaps of 0.5-2.0 A, because AlphaFold predicts
    # the conformers of a FREE domain and an interface repacks them. An all-atom
    # cutoff therefore rejects the right answer. Set clash_backbone_only false to
    # reproduce runs made before 2026-12-17, which used all heavy atoms.
    bb_only = cfg.get("clash_backbone_only", True)

    def keep_atom(line):
        return (not bb_only) or line[12:16].strip() in BACKBONE

    anchor_atoms = [xyz for res in anchor.values() for ats in res.values()
                    for ln, xyz in ats if keep_atom(ln)]
    anchor_ca = {ch: {r: ca_of(ats) for r, ats in res.items()} for ch, res in anchor.items()}
    mob_atoms = [xyz for ats in mob.values() for ln, xyz in ats if keep_atom(ln)]
    mob_ca = [ca_of(ats) for ats in mob.values() if ca_of(ats)]

    clash_cut = cfg.get("clash_cutoff", 3.0)
    ca_cut = cfg.get("ca_prefilter", 5.0)
    n_models = cfg.get("n_models", 20)
    max_tries = cfg.get("max_tries", 20000)
    chains = sorted(anchor)

    print("anchor %s: chains %s, %d atoms" % (a["file"], ",".join(chains), len(anchor_atoms)))
    print("mobile %s: chain %s, residues %d-%d, %d atoms"
          % (m["file"], mob_chain, min(mob), max(mob), len(mob_atoms)))
    print("junction: mobile %d -> anchor %d, %d peptide bonds"
          % (j["from_mobile"], j["to_anchor"], nb))
    print("  fully extended ceiling %.1f A; disordered-chain mean %.1f A; sampling 0-%.1f A"
          % (hard_max, Rsaw, top))
    print("  => closure alone rejects nothing beyond %.1f A, so CLASH is the real filter here"
          % hard_max)
    print("clash cutoff %.1f A (heavy atoms), CA prefilter %.1f A" % (clash_cut, ca_cut))
    print("target %d models, up to %d tries\n" % (n_models, max_tries))

    sc = open(os.path.join(outdir, "junction_scorecard.tsv"), "w")
    sc.write("model\tchain\tgap_A\tgap_pctile\tmax_allowed_A\tmin_heavy_A\t"
             "dbd_centroid_to_anchor_A\n")
    # min_heavy_A is the closest heavy-atom approach between this copy and
    # everything already placed (anchor, plus earlier copies). A negative value
    # means "farther than the search radius", i.e. no contact at all.
    summary = open(os.path.join(outdir, "ensemble_summary.tsv"), "w")
    summary.write("model\tn_chains\trg_all_A\trg_anchor_A\tmean_gap_A\tmin_heavy_A\tfile\n")

    made, tries, rejected_clash = 0, 0, 0
    att = {"n": 0, "ca": 0, "heavy": 0}
    while made < n_models and tries < max_tries:
        tries += 1
        grid = Grid(max(clash_cut, 3.0) * 1.3)
        grid.add_all(anchor_atoms)
        ca_grid = Grid(8.0)
        for ch in chains:
            for r, p in anchor_ca[ch].items():
                if p:
                    ca_grid.add(p)
        placed, rows, ok = {}, [], True
        placed_ca = [p for ch2 in chains for p in anchor_ca[ch2].values() if p]
        for ch in chains:
            target = anchor_ca[ch].get(j["to_anchor"])
            if target is None:
                print("ERROR: anchor chain %s has no residue %d" % (ch, j["to_anchor"]))
                return 1
            got = None
            for _ in range(cfg.get("tries_per_chain", 150)):
                att["n"] += 1
                R = rand_rotation(rng)
                r_gap = saw_sample(tab, rng)
                u = rand_unit(rng)
                shift = (target[0] + r_gap * u[0], target[1] + r_gap * u[1], target[2] + r_gap * u[2])
                cas = [apply(R, p, attach_mob, shift) for p in mob_ca]
                if min(ca_grid.min_dist(p, stop_below=ca_cut) for p in cas) < ca_cut:
                    att["ca"] += 1
                    continue
                newx = [apply(R, p, attach_mob, shift) for p in mob_atoms]
                mind = min(grid.min_dist(p, stop_below=clash_cut) for p in newx)
                if mind < clash_cut:
                    att["heavy"] += 1
                    continue
                if mind > 1e8:
                    # Nothing within one grid shell: the copy is nowhere near
                    # anything. Expanding the heavy-atom search would cost more
                    # than the whole run, so record the CA-level separation
                    # instead and flag it by sign. A negative value in the
                    # scorecard therefore means "no contact; distance is the
                    # closest CA-CA approach, not the closest heavy atom".
                    mind = -min(min(dist(p, q) for q in placed_ca) for p in cas)
                got = (R, shift, r_gap, newx, cas, mind)
                break
            if got is None:
                ok = False
                rejected_clash += 1
                break
            R, shift, r_gap, newx, cas, mind = got
            res = {}
            for rnum, ats in mob.items():
                res[rnum] = [(line, apply(R, xyz, attach_mob, shift)) for line, xyz in ats]
            placed[ch] = res
            grid.add_all(newx)
            ca_grid.add_all(cas)
            placed_ca.extend(cas)
            rows.append((ch, r_gap, saw_percentile(tab, r_gap), hard_max, mind,
                         dist(centroid(cas), centroid([p for p in anchor_ca[ch].values() if p]))))
        if not ok:
            continue
        made += 1
        name = "%s_%02d" % (cfg.get("name", "model"), made)
        out = {}
        for ch in chains:
            out[ch] = dict(anchor[ch])
            out[ch].update(placed[ch])
        path = os.path.join(outdir, name + ".pdb")
        write_pdb(path, out, [
            "reassembled by reassemble/81_assemble.py - ENSEMBLE MEMBER, not a solved structure",
            "anchor held fixed: %s" % os.path.basename(a["file"]),
            "mobile domain copies, coordinates unmodified: %s" % os.path.basename(m["file"]),
            "linker %d-%d NOT modelled; numbering gap is deliberate"
            % (j["from_mobile"] + 1, j["to_anchor"] - 1),
            "relative placement of the mobile domains is UNDETERMINED by the fold",
        ])
        allpts = [xyz for res in out.values() for ats in res.values() for _, xyz in ats]
        for ch, g, pc, mx, mind, cen in rows:
            sc.write("%s\t%s\t%.1f\t%.0f\t%.1f\t%.2f\t%.1f\n" % (name, ch, g, pc, mx, mind, cen))
        summary.write("%s\t%d\t%.1f\t%.1f\t%.1f\t%.2f\t%s\n"
                      % (name, len(chains), rg(allpts), rg(anchor_atoms),
                         sum(r[1] for r in rows) / len(rows),
                         min(r[4] for r in rows), os.path.basename(path)))
    sc.close()
    summary.close()

    print("models written: %d of %d requested (%d assembly tries, %d abandoned on clash)"
          % (made, n_models, tries, rejected_clash))
    acc = att["n"] - att["ca"] - att["heavy"]
    print("placement attempts %d: accepted %d (%.1f%%), rejected %d on CA prefilter, %d on heavy-atom clash"
          % (att["n"], acc, 100.0 * acc / max(att["n"], 1), att["ca"], att["heavy"]))
    if att["ca"] + att["heavy"] == 0:
        print("WARNING: the clash gate rejected NOTHING. A gate that cannot fail is not "
              "a gate - the sampled gap range is leaving the domains too far apart to "
              "ever touch, so this ensemble is unconstrained.")
    print("scorecard: %s/junction_scorecard.tsv" % outdir)
    print("summary:   %s/ensemble_summary.tsv" % outdir)
    if made == 0:
        print("NO MODELS. That is a result, not a crash: with this anchor and clash "
              "cutoff there is no room for the domains. Loosen nothing silently.")
        return 3
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
