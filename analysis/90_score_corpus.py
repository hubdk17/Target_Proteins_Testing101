#!/usr/bin/env python3
"""Read every AF2 initial-guess score table in results/score_tables/ and report, in one
place, what the whole programme's gate-3 corpus actually says.

Stdlib only, CPU, seconds. Three questions it answers, each of which needs more than one
table and so could not be asked until the tables were collected:

  1. PER TABLE: how many designs, the pae_interaction spread, how many pass the gate.
  2. REPEATS: every design name that appears in more than one table, split into
     BIT-IDENTICAL (a re-score of a cached prediction -- not a replicate) and DIFFERING
     (a genuine re-prediction). The differing ones are the only measurement of the gate's
     own reproducibility we have outside IL-6.
  3. PREDICTORS: across all rows, does any cheaper quantity track pae_interaction? A
     feature that did would be a pre-GPU filter; one that does not must not be used as one.

Usage:  python3 analysis/90_score_corpus.py [score_table_dir]
"""
import os, sys, math, glob

GATE = 10.0          # published calibration for pae_interaction
SATURATE = 31.0      # above this the score is pinned at the ceiling


def read_table(path):
    """Return (header, [dict per row]). Columns are read BY NAME, never by position."""
    rows, header = [], None
    with open(path) as fh:
        for line in fh:
            if not line.startswith("SCORE:"):
                continue
            parts = line.split()[1:]
            if header is None and parts and not _is_num(parts[0]):
                header = parts
                continue
            if header is None:
                continue
            if len(parts) != len(header):
                continue
            rows.append(dict(zip(header, parts)))
    return header, rows


def _is_num(s):
    try:
        float(s)
        return True
    except ValueError:
        return False


def fnum(row, key):
    """Numeric value of a column, or None. 'nan' is None: the self-consistency tables
    score the binder alone, so every complex column in them is nan and must be dropped
    rather than compared against a real complex score."""
    v = row.get(key)
    if v is None or not _is_num(v):
        return None
    f = float(v)
    if f != f:
        return None
    return f


def pearson(xs, ys):
    n = len(xs)
    if n < 3:
        return None
    mx, my = sum(xs) / n, sum(ys) / n
    sx = math.sqrt(sum((x - mx) ** 2 for x in xs))
    sy = math.sqrt(sum((y - my) ** 2 for y in ys))
    if sx == 0 or sy == 0:
        return None
    return sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / (sx * sy)


def spearman(xs, ys):
    def rank(vs):
        order = sorted(range(len(vs)), key=lambda i: vs[i])
        r = [0.0] * len(vs)
        i = 0
        while i < len(order):
            j = i
            while j + 1 < len(order) and vs[order[j + 1]] == vs[order[i]]:
                j += 1
            avg = (i + j) / 2.0 + 1
            for k in range(i, j + 1):
                r[order[k]] = avg
            i = j + 1
        return r
    if len(xs) < 3:
        return None
    return pearson(rank(xs), rank(ys))


def median(vs):
    s = sorted(vs)
    n = len(s)
    if not n:
        return None
    return s[n // 2] if n % 2 else 0.5 * (s[n // 2 - 1] + s[n // 2])


def main():
    d = sys.argv[1] if len(sys.argv) > 1 else "results/score_tables"
    files = sorted(glob.glob(os.path.join(d, "*.sc")))
    if not files:
        sys.exit("no .sc files under %s" % d)

    print("=== 1. EVERY SCORE TABLE (pae_interaction, gate = %.0f) ===" % GATE)
    print("%-42s %5s %7s %7s %7s %6s %6s" %
          ("table", "n", "min", "median", "max", "<gate", ">=%.0f" % SATURATE))
    print("-" * 86)
    by_design = {}      # design name -> [(table, pae, whole row tuple)]
    allrows = []
    total = 0
    for f in files:
        header, rows = read_table(f)
        paes = [fnum(r, "pae_interaction") for r in rows]
        paes = [p for p in paes if p is not None]
        if not paes:
            print("%-42s %5d   (no pae_interaction column)" % (os.path.basename(f), len(rows)))
            continue
        total += len(paes)
        print("%-42s %5d %7.2f %7.2f %7.2f %6d %6d" % (
            os.path.basename(f), len(paes), min(paes), median(paes), max(paes),
            sum(1 for p in paes if p < GATE), sum(1 for p in paes if p >= SATURATE)))
        for r in rows:
            name = r.get("description", "?")
            p = fnum(r, "pae_interaction")
            if p is None:
                continue
            by_design.setdefault(name, []).append((os.path.basename(f), p, r))
            allrows.append(r)
    print("-" * 86)
    print("%d tables, %d scored designs in total" % (len(files), total))

    print()
    print("=== 2. DESIGNS SCORED MORE THAN ONCE ===")
    print("A repeat is only a REPLICATE if the numbers differ; identical numbers mean the")
    print("second job re-scored a cached prediction (predict.py skips inputs already in")
    print("cplx_out), which measures nothing.")
    print()
    ident, repl = [], []
    for name, entries in sorted(by_design.items()):
        if len(entries) < 2:
            continue
        vals = [e[1] for e in entries]
        spread = max(vals) - min(vals)
        (ident if spread == 0.0 else repl).append((name, entries, spread))
    print("%d design names appear in more than one table: %d bit-identical, %d differing"
          % (len(ident) + len(repl), len(ident), len(repl)))
    if ident:
        tabpairs = {}
        for name, entries, _ in ident:
            key = " + ".join(sorted(set(e[0] for e in entries)))
            tabpairs[key] = tabpairs.get(key, 0) + 1
        print()
        print("  bit-identical (CACHE RE-SCORE, not a replicate):")
        for k, v in sorted(tabpairs.items(), key=lambda kv: -kv[1]):
            print("    %4d designs  %s" % (v, k))
    if repl:
        print()
        print("  differing (GENUINE RE-PREDICTION) -- the gate's own reproducibility:")
        print("    %-34s %8s %8s %8s  %s" % ("design", "lo", "hi", "delta", "tables"))
        deltas = []
        flips = 0
        for name, entries, spread in sorted(repl, key=lambda t: -t[2]):
            vals = [e[1] for e in entries]
            deltas.append(spread)
            if min(vals) < GATE <= max(vals):
                flips += 1
            print("    %-34s %8.3f %8.3f %8.3f  %s" % (
                name[:34], min(vals), max(vals), spread,
                ", ".join(e[0].replace("cp_", "")[:22] for e in entries)))
        print()
        print("    n=%d repeats; |delta| mean %.3f, median %.3f, max %.3f" % (
            len(deltas), sum(deltas) / len(deltas), median(deltas), max(deltas)))
        print("    %d of %d cross the gate between runs (pass in one job, fail in the other)"
              % (flips, len(deltas)))
        big = sum(1 for x in deltas if x > 3.0)
        print("    %d of %d move more than 3 units, the amount needed to resolve one design"
              % (big, len(deltas)))
        # The flip rate over all repeats understates the risk where it matters: a design
        # scoring 26 cannot flip. The decision-relevant denominator is designs whose mean
        # sits within one noise width of the gate.
        near = [(n, e) for (n, e, _sp) in repl
                if abs(sum(x[1] for x in e) / len(e) - GATE) <= 3.0]
        nflip = sum(1 for n, e in near
                    if min(x[1] for x in e) < GATE <= max(x[1] for x in e))
        if near:
            print("    NEAR THE GATE (mean within 3 units of %.0f): %d repeats, %d flip = %.0f%%"
                  % (GATE, len(near), nflip, 100.0 * nflip / len(near)))
        # Which designs supplied the replicates: a band measured mostly on one target is
        # not a programme-wide band.
        fams = {}
        for n, e, _sp in repl:
            fam = n.split("_")[0]
            fams[fam] = fams.get(fam, 0) + 1
        print("    repeats by design family: %s" % ", ".join(
            "%s %d" % (k, v) for k, v in sorted(fams.items(), key=lambda kv: -kv[1])))

    print()
    print("=== 3. DOES ANY CHEAPER NUMBER PREDICT THE GATE? ===")
    print("Correlation of each column with pae_interaction over all rows that have both.")
    print("A strong correlation would be a pre-GPU filter; a weak one must never be used as")
    print("one. Computed on the whole corpus and on the sub-gate designs alone, because a")
    print("correlation driven by saturated failures says nothing about ranking passers.")
    cols = [c for c in ("plddt_binder", "plddt_total", "plddt_target", "pae_binder",
                        "pae_target", "binder_aligned_rmsd", "target_aligned_rmsd")]
    for label, subset in (("all rows", allrows),
                          ("pae_interaction < %.0f only" % GATE,
                           [r for r in allrows if (fnum(r, "pae_interaction") or 99) < GATE])):
        print()
        print("  %s (n=%d)" % (label, len(subset)))
        print("    %-22s %6s %9s %9s" % ("column", "n", "pearson", "spearman"))
        for c in cols:
            xs, ys = [], []
            for r in subset:
                a, b = fnum(r, c), fnum(r, "pae_interaction")
                if a is not None and b is not None:
                    xs.append(a)
                    ys.append(b)
            if len(xs) < 3:
                print("    %-22s %6d        --        --" % (c, len(xs)))
                continue
            pr, sr = pearson(xs, ys), spearman(xs, ys)
            print("    %-22s %6d %9s %9s" % (
                c, len(xs),
                "%.3f" % pr if pr is not None else "--",
                "%.3f" % sr if sr is not None else "--"))


if __name__ == "__main__":
    main()
