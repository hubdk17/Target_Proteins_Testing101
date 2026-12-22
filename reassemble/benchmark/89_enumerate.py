#!/usr/bin/env python3
"""Generate SEVERAL plausible arrangements of two domains, not one.

Why this exists. Measured on the benchmark: a single prediction can be very
confident and still be incomplete. Adenylate kinase came back as the closed
state at 1.87 A with the most confident error matrix in the set, while an open
state sits 7.13 A away and nothing in the matrix mentions it. Calmodulin came
back ~10 A from BOTH of its solved states. Predicted error reports confidence in
the structure that was drawn, never how many structures the protein has.

So this tool takes the domains AS PREDICTED, keeps each one rigid, and
enumerates where the second can sit relative to the first: uniform orientation,
junction distance drawn from the end-to-end distribution of a disordered chain
of the right length, rejected on backbone clash. It then returns a DIVERSE
subset rather than many near-copies, and, if given solved structures, reports
how close the set gets to each of them next to the single prediction's own
score, which is the baseline it has to beat.

Six degrees of freedom, which is the regime where this project's own docking
search already worked; the 24-dimensional free search did not.

  python3 89_enumerate.py <model.pdb> --units 9-71,85-145 --bonds 14 [--offset N]
      [--out DIR] [--n 4000] [--keep 40] [--seed 7] [--clash 3.0]
      [--refs file.pdb:label,file.pdb:label]

Stdlib only. Deterministic for a given seed.
"""
import importlib.util
import math
import os
import random
import sys

HERE = os.path.dirname(os.path.abspath(__file__))


def _load(name, rel):
    spec = importlib.util.spec_from_file_location(name, os.path.join(HERE, rel))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


st = _load("st", "../85_steer.py")
asm = _load("asm", "../81_assemble.py")


def rand_rotation(rng):
    """Uniform random rotation (Shoemake), via the project's quaternion helper."""
    u1, u2, u3 = rng.random(), rng.random(), rng.random()
    a, b = math.sqrt(1 - u1), math.sqrt(u1)
    q = (a * math.sin(2 * math.pi * u2), a * math.cos(2 * math.pi * u2),
         b * math.sin(2 * math.pi * u3), b * math.cos(2 * math.pi * u3))
    return st.quat_mat(q)


def rand_dir(rng):
    while True:
        v = [rng.gauss(0, 1) for _ in range(3)]
        n = math.sqrt(sum(x * x for x in v))
        if n > 1e-6:
            return [x / n for x in v]


def bounding_sphere(pts):
    c = st.centroid(pts)
    return c, max(st.dist(c, p) for p in pts)


def clashes(fixed, fixed_sphere, moved, cutoff):
    """True if any pair of backbone atoms is closer than cutoff.

    Two bounding spheres that do not reach each other cannot contain a clash, so
    that case is settled without touching the atoms; it is the common case here
    because most random placements land far away. Everything else is checked
    exactly, atom by atom. The bound is conservative in the safe direction: it
    can only ever skip work, never pass a real overlap.
    """
    c1, r1 = fixed_sphere
    c2, r2 = bounding_sphere(moved)
    if st.dist(c1, c2) > r1 + r2 + cutoff:
        return False
    cut2 = cutoff * cutoff
    for p in moved:
        px, py, pz = p
        for q in fixed:
            if ((px - q[0]) ** 2 + (py - q[1]) ** 2 + (pz - q[2]) ** 2) < cut2:
                return True
    return False


def main(argv):
    if not argv:
        print(__doc__)
        return 2
    model = argv[0]
    units = bonds = None
    offset, out, n_draws, keep_n, seed, clash = 0, "enumerate_out", 4000, 40, 7, 3.0
    refs = []
    dump = None
    i = 1
    while i < len(argv):
        a = argv[i]
        if a == "--units":
            units = [tuple(int(x) for x in p.split("-")) for p in argv[i + 1].split(",")]
        elif a == "--bonds":
            bonds = int(argv[i + 1])
        elif a == "--offset":
            offset = int(argv[i + 1])
        elif a == "--out":
            out = argv[i + 1]
        elif a == "--n":
            n_draws = int(argv[i + 1])
        elif a == "--keep":
            keep_n = int(argv[i + 1])
        elif a == "--seed":
            seed = int(argv[i + 1])
        elif a == "--clash":
            clash = float(argv[i + 1])
        elif a == "--scores":
            dump = argv[i + 1]
        elif a == "--refs":
            for spec in argv[i + 1].split(","):
                p, _, lab = spec.partition(":")
                refs.append((p, lab or p))
        i += 2 if a.startswith("--") else 1
    if units is None or bonds is None or len(units) != 2:
        print("need --units a-b,c-d and --bonds N (exactly two units)")
        return 2

    chains = st.read_pdb(model, offset=offset)
    resmap = chains[sorted(chains)[0]]
    (a1, z1), (a2, z2) = units
    u1 = {r: resmap[r] for r in resmap if a1 <= r <= z1}
    u2 = {r: resmap[r] for r in resmap if a2 <= r <= z2}
    if not u1 or not u2:
        print("a unit is empty - check --offset against the model's numbering")
        return 1

    fixed_bb = st.heavy_list(u1, backbone_only=True)
    fixed_sphere = None  # set after the list is built
    mob_res = sorted(u2)
    mob_atoms = [(r, n, xyz) for r in mob_res for n, xyz, _ in u2[r]]
    mob_bb_idx = [k for k, (r, n, xyz) in enumerate(mob_atoms) if n in st.BACKBONE]
    mob_ca_idx = [k for k, (r, n, xyz) in enumerate(mob_atoms) if n == "CA"]
    pts0 = [xyz for _, _, xyz in mob_atoms]

    fixed_sphere = bounding_sphere(fixed_bb)
    att1 = st.ca_list(u1, [z1])[0]          # last CA of the fixed unit
    att2 = st.ca_list(u2, [a2])[0]          # first CA of the mobile unit

    hard = 3.8 * bonds
    tab = asm.saw_table(bonds, hard)
    rng = random.Random(seed)

    kept, tries, rej_clash = [], 0, 0
    for _ in range(n_draws):
        tries += 1
        R = rand_rotation(rng)
        gap = asm.saw_sample(tab, rng)
        d = rand_dir(rng)
        target = (att1[0] + d[0] * gap, att1[1] + d[1] * gap, att1[2] + d[2] * gap)
        moved = st.apply_all(pts0, R, att2, target)
        if clashes(fixed_bb, fixed_sphere, [moved[k] for k in mob_bb_idx], clash):
            rej_clash += 1
            continue
        kept.append((gap, [moved[k] for k in mob_ca_idx], moved))

    print("# model     %s" % os.path.basename(model))
    print("# units     %d-%d fixed, %d-%d placed; junction %d bonds "
          "(hard limit %.1f A, typical %.1f A)"
          % (a1, z1, a2, z2, bonds, hard, asm.saw_scale(bonds)))
    print("# draws %d, accepted %d (%.1f%%), rejected on backbone clash %d"
          % (tries, len(kept), 100.0 * len(kept) / max(tries, 1), rej_clash))
    if not kept:
        print("nothing accepted - the clash gate or the junction length is wrong")
        return 1
    if rej_clash == 0:
        print("# WARNING: the clash gate rejected nothing, so it is not doing anything")

    # diverse subset: unit 1 never moves, so the arrangement difference between
    # two models is just the RMSD between their placed CA sets - no fitting.
    def rmsd(p, q):
        return math.sqrt(sum((a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2 + (a[2] - b[2]) ** 2
                             for a, b in zip(p, q)) / len(p))

    chosen = [kept[0]]
    while len(chosen) < min(keep_n, len(kept)):
        far, best = None, -1.0
        for cand in kept:
            d = min(rmsd(cand[1], c[1]) for c in chosen)
            if d > best:
                best, far = d, cand
        chosen.append(far)
    print("# kept %d diverse arrangements (greedy, min pairwise spread %.1f A)"
          % (len(chosen), min(min(rmsd(c[1], d[1]) for d in chosen if d is not c)
                              for c in chosen)))

    os.makedirs(out, exist_ok=True)
    u1_lines = []
    for r in sorted(u1):
        for n, xyz, rn in u1[r]:
            u1_lines.append((r, n, rn, xyz))
    paths = []
    for k, (gap, cas, moved) in enumerate(chosen, 1):
        p = os.path.join(out, "arrangement_%03d.pdb" % k)
        with open(p, "w") as f:
            f.write("REMARK  arrangement %d, junction span %.1f A (%.0fth pct)\n"
                    % (k, gap, 100 * asm.saw_percentile(tab, gap)))
            num = 1
            for r, n, rn, xyz in u1_lines:
                f.write("ATOM  %5d %-4s %3s A%4d    %8.3f%8.3f%8.3f  1.00  0.00\n"
                        % (num, (" " + n) if len(n) < 4 else n, rn, r,
                           xyz[0], xyz[1], xyz[2]))
                num += 1
            for (r, n, _), xyz in zip(mob_atoms, moved):
                rn = u2[r][0][2]
                f.write("ATOM  %5d %-4s %3s A%4d    %8.3f%8.3f%8.3f  1.00  0.00\n"
                        % (num, (" " + n) if len(n) < 4 else n, rn, r,
                           xyz[0], xyz[1], xyz[2]))
                num += 1
            f.write("END\n")
        paths.append(p)

    per_ref, baselines = {}, {}
    if refs:
        print("\n## how close does the SET get, against the single prediction")
        print("reference\tprediction_A\tbest_sampled_A\tbest_kept_A\tmodel\tgain_A")
        fixed_ca = {r: st.ca_list(u1, [r])[0] for r in sorted(u1)
                    if st.ca_list(u1, [r])}
        pred_ca = {r: st.ca_list(resmap, [r])[0] for r in sorted(resmap)
                   if st.ca_list(resmap, [r])}
        for path, lab in refs:
            ref = st.read_pdb(path)
            refmap = ref[sorted(ref)[0]]
            rca = {r: st.ca_list(refmap, [r])[0] for r in sorted(refmap)
                   if st.ca_list(refmap, [r])}
            common = [r for r in sorted(set(pred_ca) & set(rca))
                      if a1 <= r <= z1 or a2 <= r <= z2]
            if len(common) < 20:
                print("%s\tonly %d shared residues - check the offset" % (lab, len(common)))
                continue
            base = st.superpose_rmsd([pred_ca[r] for r in common],
                                     [rca[r] for r in common])
            # Two different questions, reported separately: did the SAMPLING
            # find a close arrangement at all, and did the diverse subset we
            # actually keep still contain one. Reporting only the second
            # confuses a selection problem with a search problem.
            best_all = None
            for (gap, cas, moved) in kept:
                pos = dict(fixed_ca)
                pos.update({r: x for (r, n, _), x in zip(mob_atoms, moved)
                            if n == "CA"})
                v = st.superpose_rmsd([pos[r] for r in common],
                                      [rca[r] for r in common])
                if best_all is None or v < best_all:
                    best_all = v
            best, who = None, None
            for p, (gap, cas, moved) in zip(paths, chosen):
                pos = dict(fixed_ca)
                pos.update({r: x for (r, n, _), x in zip(mob_atoms, moved)
                            if n == "CA"})
                v = st.superpose_rmsd([pos[r] for r in common],
                                      [rca[r] for r in common])
                if best is None or v < best:
                    best, who = v, os.path.basename(p)
            print("%s\t%.2f\t%.2f\t%.2f\t%s\t%+.2f"
                  % (lab, base, best_all, best, who, base - best_all))
            if dump is not None:
                # Every accepted arrangement's distance to this reference, one
                # row per arrangement, so the whole sampled population can be
                # looked at rather than only its best member.
                per_ref[lab] = []
                baselines[lab] = base
                for (gap, cas, moved) in kept:
                    pos = dict(fixed_ca)
                    pos.update({r: x for (r, n, _), x in zip(mob_atoms, moved)
                                if n == "CA"})
                    per_ref[lab].append(
                        st.superpose_rmsd([pos[r] for r in common],
                                          [rca[r] for r in common]))
        if dump is not None and per_ref:
            labs = [l for l in per_ref]
            with open(dump, "w") as fh:
                fh.write("# one row per ACCEPTED arrangement; CA RMSD to each reference\n")
                fh.write("# single prediction: %s\n" % "; ".join(
                    "%s %.2f" % (l, baselines[l]) for l in labs))
                fh.write("gap_A\t%s\n" % "\t".join(labs))
                for k, (gap, cas, moved) in enumerate(kept):
                    fh.write("%.2f\t%s\n" % (
                        gap, "\t".join("%.3f" % per_ref[l][k] for l in labs)))
            print("\nwrote per-arrangement scores to %s (%d rows)" % (dump, len(kept)))
        print("\n# gain is how much closer the best member of the set gets than the")
        print("# single prediction. A set that only matches what was predicted")
        print("# anyway has gained nothing, and that is the result to report.")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
