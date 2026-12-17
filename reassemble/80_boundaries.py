#!/usr/bin/env python3
"""Step 1 of the reassembly layer: call domain boundaries from a fold, not by eye.

Reads a ColabFold/AF2 `*_scores_*.json` (needs `plddt` and `pae`) for the FULL
chain and reports:
  - contiguous ordered blocks (pLDDT above a cutoff, at least a minimum length)
  - the linkers between them, with their length in peptide bonds
  - the mean predicted aligned error WITHIN each block and BETWEEN each pair

The between-block error is the number that decides whether a relative
orientation is determined at all. If it sits at the matrix ceiling, no amount
of careful placement recovers an orientation that the fold never had: the
honest output of the layer is an ensemble.

Why read this instead of using the domain names we already had: on p53 our
labelled domains (94-312, 319-360) carried ~19 and ~7 disordered flanking
residues, and treating the flanks as structure made the linker look 6 residues
long when it is really 32.

Stdlib only. Runs in seconds; still submit it as a job.

A core is an ordered BLOCK, which is not the same thing as a domain, so a
second pass turns cores into structural UNITS using the error matrix rather
than pLDDT: a core is split where its two halves predict each other far worse
than they predict themselves, and consecutive cores are merged where they
predict each other about as well as they predict themselves. On c-Src the
unfixed pass fused SH3 with SH2 (they touch each other at only 7 heavy-atom
contacts in the crystal) and split the kinase domain in two at its disordered
406-424 loop (347 contacts across that split). Both are corrected by the pass.

  python3 reassemble/80_boundaries.py <scores.json> [--offset N] [--cut 70] [--min-len 5]
      [--split-ratio 2.0] [--merge-ratio 1.5] [--min-unit 20]

--offset is added to the 1-based array index to get real residue numbers
(0 when the fold covered the whole chain from residue 1).
"""
import json
import sys


def mean(xs):
    xs = list(xs)
    return sum(xs) / len(xs) if xs else float("nan")


def ordered_blocks(plddt, cut, min_len):
    blocks, cur = [], []
    for i, v in enumerate(plddt, start=1):
        if v > cut:
            cur.append(i)
        else:
            if len(cur) >= min_len:
                blocks.append((cur[0], cur[-1]))
            cur = []
    if len(cur) >= min_len:
        blocks.append((cur[0], cur[-1]))
    return blocks


def merge_close(blocks, max_gap):
    """Join blocks separated by a short dip (a flexible loop inside one domain)."""
    if not blocks:
        return []
    out = [list(blocks[0])]
    for a, b in blocks[1:]:
        if a - out[-1][1] - 1 <= max_gap:
            out[-1][1] = b
        else:
            out.append([a, b])
    return [tuple(x) for x in out]


def block_pae(pae, b1, b2):
    (a1, z1), (a2, z2) = b1, b2
    f = [pae[i][j] for i in range(a1 - 1, z1) for j in range(a2 - 1, z2)]
    r = [pae[j][i] for i in range(a1 - 1, z1) for j in range(a2 - 1, z2)]
    return (mean(f) + mean(r)) / 2.0, max(f + r)


def split_core(pae, core, min_unit, split_ratio):
    """Best internal boundary of one core, or None.

    Scores each candidate split by how much worse the two halves predict each
    other than they predict themselves. A single domain stays near 1; a pair of
    domains joined by an ordered linker rises well above it. Measured on c-Src:
    the SH3/SH2 core peaks at 2.34 right at the real boundary, while the two
    halves of the kinase domain never exceed 1.38.
    """
    a, z = core
    best = None
    for k in range(a + min_unit - 1, z - min_unit + 1):
        inter, _ = block_pae(pae, (a, k), (k + 1, z))
        i1, _ = block_pae(pae, (a, k), (a, k))
        i2, _ = block_pae(pae, (k + 1, z), (k + 1, z))
        ratio = inter / max(i1, i2)
        if best is None or ratio > best[0]:
            best = (ratio, k)
    if best is None or best[0] < split_ratio:
        return None
    return best  # (ratio, last residue index of the first half)


def structural_units(pae, cores, min_unit, split_ratio, merge_ratio):
    """Cores -> units: split fused domains, then merge one domain split in two.

    Returns (units, notes) where notes records every change made, so the output
    always says what it did rather than quietly reporting different boundaries.
    """
    notes = []
    units = []
    for i, c in enumerate(cores, 1):
        queue = [c]
        while queue:
            cur = queue.pop(0)
            if cur[1] - cur[0] + 1 < 2 * min_unit:
                units.append(cur)
                continue
            hit = split_core(pae, cur, min_unit, split_ratio)
            if hit is None:
                units.append(cur)
            else:
                ratio, k = hit
                notes.append("core%d split after index %d (halves predict each other "
                             "%.2fx worse than themselves)" % (i, k, ratio))
                queue = [(cur[0], k), (k + 1, cur[1])] + queue
    merged = [units[0]] if units else []
    for b in units[1:]:
        a = merged[-1]
        inter, _ = block_pae(pae, a, b)
        i1, _ = block_pae(pae, a, a)
        i2, _ = block_pae(pae, b, b)
        ratio = inter / max(i1, i2)
        if ratio <= merge_ratio:
            notes.append("merged %d-%d with %d-%d (they predict each other only "
                         "%.2fx worse than themselves: one domain, not two)"
                         % (a[0], a[1], b[0], b[1], ratio))
            merged[-1] = (a[0], b[1])
        else:
            merged.append(b)
    return merged, notes


def main(argv):
    if not argv:
        print(__doc__)
        return 2
    path = argv[0]
    offset = 0
    cut = 70.0
    min_len = 5
    max_gap = 10
    split_ratio = 2.0
    merge_ratio = 1.5
    min_unit = 20
    for i, a in enumerate(argv):
        if a == "--offset":
            offset = int(argv[i + 1])
        elif a == "--cut":
            cut = float(argv[i + 1])
        elif a == "--min-len":
            min_len = int(argv[i + 1])
        elif a == "--max-gap":
            max_gap = int(argv[i + 1])
        elif a == "--split-ratio":
            split_ratio = float(argv[i + 1])
        elif a == "--merge-ratio":
            merge_ratio = float(argv[i + 1])
        elif a == "--min-unit":
            min_unit = int(argv[i + 1])

    d = json.load(open(path))
    for k in ("plddt", "pae"):
        if k not in d:
            print("ERROR: %s has no '%s' key; this is not an AF2 scores json" % (path, k))
            return 1
    plddt, pae = d["plddt"], d["pae"]
    n = len(plddt)
    if len(pae) != n:
        print("ERROR: pae is %dx%d but plddt is %d long" % (len(pae), len(pae[0]), n))
        return 1
    ceiling = d.get("max_pae", max(max(r) for r in pae))

    raw = ordered_blocks(plddt, cut, min_len)
    blocks = merge_close(raw, max_gap)
    print("# file      %s" % path)
    print("# residues  %d (offset %+d -> %d..%d)" % (n, offset, 1 + offset, n + offset))
    print("# pLDDT cutoff %.0f, min block %d, merged dips up to %d res" % (cut, min_len, max_gap))
    print("# PAE ceiling %.2f A" % ceiling)
    print("# global pLDDT %.1f  pTM %s  ipTM %s" % (mean(plddt), d.get("ptm"), d.get("iptm")))

    if not blocks:
        print("\nNo ordered block found. Nothing to reassemble.")
        return 0

    print("\n## cores")
    print("core\tstart\tend\tlen\tmean_plddt\tmean_pae_internal")
    for i, b in enumerate(blocks, 1):
        m, _ = block_pae(pae, b, b)
        print("core%d\t%d\t%d\t%d\t%.1f\t%.1f"
              % (i, b[0] + offset, b[1] + offset, b[1] - b[0] + 1,
                 mean(plddt[b[0] - 1:b[1]]), m))

    units, notes = structural_units(pae, blocks, min_unit, split_ratio, merge_ratio)
    print("\n## structural units (cores after the error-matrix split/merge pass)")
    print("# a core is an ordered BLOCK; a unit is what behaves as one rigid body")
    print("unit\tstart\tend\tlen\tmean_plddt\tmean_pae_internal")
    for i, b in enumerate(units, 1):
        m, _ = block_pae(pae, b, b)
        print("unit%d\t%d\t%d\t%d\t%.1f\t%.1f"
              % (i, b[0] + offset, b[1] + offset, b[1] - b[0] + 1,
                 mean(plddt[b[0] - 1:b[1]]), m))
    if notes:
        for t in notes:
            print("# %s" % t)
    else:
        print("# no change: every core already behaves as one unit")

    print("\n## linkers (between consecutive units)")
    print("linker\tstart\tend\tn_res\tn_bonds\tmean_plddt\tmax_span_A\tsaw_mean_A")
    for i in range(len(units) - 1):
        a = units[i][1] + 1
        z = units[i + 1][0] - 1
        nres = z - a + 1
        nb = nres + 1  # peptide bonds from unit_i end CA to unit_i+1 start CA
        if nres <= 0:
            # the two units are directly bonded: this is a split boundary inside
            # one ordered stretch, not a linker, and it constrains nothing.
            print("link%d\tdirect\tdirect\t0\t1\t-\t3.8\t1.9"
                  "\t# units %d and %d are contiguous, no linker to span"
                  % (i + 1, i + 1, i + 2))
            continue
        # fully extended ceiling, and the mean end-to-end of a self-avoiding
        # disordered chain (R0 * N^nu, R0 = 1.927 A, nu = 0.598; Hofmann 2012)
        print("link%d\t%d\t%d\t%d\t%d\t%.1f\t%.1f\t%.1f"
              % (i + 1, a + offset, z + offset, nres, nb,
                 mean(plddt[a - 1:z]), 3.8 * nb, 1.927 * (nb ** 0.598)))

    print("\n## between-unit predicted error (mean / max, A) -- the orientation test")
    print("# ratio = the pair's error divided by the worse of their two internal")
    print("# errors. It says how much worse they place each other than themselves,")
    print("# which the fraction of the ceiling alone does not.")
    print("pair\tmean_pae\tmax_pae\tratio\tverdict")
    for i in range(len(units)):
        for j in range(i + 1, len(units)):
            m, mx = block_pae(pae, units[i], units[j])
            i1, _ = block_pae(pae, units[i], units[i])
            i2, _ = block_pae(pae, units[j], units[j])
            ratio = m / max(i1, i2)
            if m >= 0.75 * ceiling:
                v = "SATURATED - orientation undetermined, ensemble required"
            elif m >= 0.4 * ceiling:
                v = "weak - orientation loosely restrained"
            elif ratio <= merge_ratio:
                v = "rigid - placed as confidently as either unit's own interior"
            else:
                v = "determined - keep this pair rigid, but %.1fx the internal error" % ratio
            for edge in (0.75 * ceiling, 0.4 * ceiling):
                if abs(m - edge) <= 0.1 * edge:
                    v += "  [BORDERLINE: within 10%% of the %.1f A band edge, " \
                         "do not read the band as a decision]" % edge
            print("unit%d-unit%d\t%.1f\t%.1f\t%.2f\t%s" % (i + 1, j + 1, m, mx, ratio, v))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
