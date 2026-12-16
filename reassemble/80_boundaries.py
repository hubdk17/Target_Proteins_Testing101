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

  python3 reassemble/80_boundaries.py <scores.json> [--offset N] [--cut 70] [--min-len 5]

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


def main(argv):
    if not argv:
        print(__doc__)
        return 2
    path = argv[0]
    offset = 0
    cut = 70.0
    min_len = 5
    max_gap = 10
    for i, a in enumerate(argv):
        if a == "--offset":
            offset = int(argv[i + 1])
        elif a == "--cut":
            cut = float(argv[i + 1])
        elif a == "--min-len":
            min_len = int(argv[i + 1])
        elif a == "--max-gap":
            max_gap = int(argv[i + 1])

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

    print("\n## linkers (between consecutive cores)")
    print("linker\tstart\tend\tn_res\tn_bonds\tmean_plddt\tmax_span_A\tsaw_mean_A")
    for i in range(len(blocks) - 1):
        a = blocks[i][1] + 1
        z = blocks[i + 1][0] - 1
        nres = z - a + 1
        nb = nres + 1  # peptide bonds from core_i end CA to core_i+1 start CA
        # fully extended ceiling, and the mean end-to-end of a self-avoiding
        # disordered chain (R0 * N^nu, R0 = 1.927 A, nu = 0.598; Hofmann 2012)
        print("link%d\t%d\t%d\t%d\t%d\t%.1f\t%.1f\t%.1f"
              % (i + 1, a + offset, z + offset, nres, nb,
                 mean(plddt[a - 1:z]) if nres > 0 else float("nan"),
                 3.8 * nb, 1.927 * (nb ** 0.598)))

    print("\n## between-core predicted error (mean / max, A) -- the orientation test")
    print("pair\tmean_pae\tmax_pae\tverdict")
    for i in range(len(blocks)):
        for j in range(i + 1, len(blocks)):
            m, mx = block_pae(pae, blocks[i], blocks[j])
            if m >= 0.75 * ceiling:
                v = "SATURATED - orientation undetermined, ensemble required"
            elif m >= 0.4 * ceiling:
                v = "weak - orientation loosely restrained"
            else:
                v = "determined - keep this pair rigid"
            print("core%d-core%d\t%.1f\t%.1f\t%s" % (i + 1, j + 1, m, mx, v))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
