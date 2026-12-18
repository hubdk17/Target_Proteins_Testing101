#!/usr/bin/env python3
"""Build the reassembly benchmark: clean references + folding inputs.

Takes raw PDB entries already fetched into a directory (see README for the S3
route; do NOT fetch on the cluster) and writes, for each benchmark protein:
  - one cleaned reference per state: chosen chain, protein only, altloc A,
    hydrogens dropped, ligands/DNA/waters removed
  - one FASTA of the construct, from SEQRES of the first state

For a two-state protein it refuses to continue unless both states share a
sequence AND a residue numbering, because that is the comparison the whole
benchmark rests on; c-Src taught us the header records disagree even when the
numbering does not.

Stdlib only.
  python3 86_build_benchmark.py <raw_dir> <out_dir>
"""
import os
import sys

AA3 = {
    'ALA': 'A', 'ARG': 'R', 'ASN': 'N', 'ASP': 'D', 'CYS': 'C', 'GLN': 'Q',
    'GLU': 'E', 'GLY': 'G', 'HIS': 'H', 'ILE': 'I', 'LEU': 'L', 'LYS': 'K',
    'MET': 'M', 'PHE': 'F', 'PRO': 'P', 'SER': 'S', 'THR': 'T', 'TRP': 'W',
    'TYR': 'Y', 'VAL': 'V',
}
# modified residues we accept, mapped to the parent amino acid. They must be in
# the SEQRES map too: c-Src's 2SRC carries a phosphotyrosine in SEQRES, and
# dropping it silently shortened the construct by one residue, which would have
# put a one-residue frame shift into every offset downstream.
MOD = {'PTR': 'Y', 'MSE': 'M', 'SEP': 'S', 'TPO': 'T', 'CSO': 'C'}

# name -> (states, chain, note). states = [(pdb_id, label), ...]
BENCH = {
    "adk": ([("4ake", "open"), ("1ake", "closed")], "A",
            "adenylate kinase, E. coli P69441, 214 res, three domains, the "
            "classic large hinge motion between two solved states"),
    "calmodulin": ([("1cll", "extended"), ("1prw", "collapsed")], "A",
                   "calmodulin, two lobes on a flexible central helix"),
    "albumin": ([("1ao6", "native")], "A",
                "human serum albumin, 585 res, three homologous domains, "
                "long and essentially rigid"),
    "klenow": ([("1kln", "dna_bound")], "A",
               "DNA polymerase I Klenow fragment, polymerase + 3'-5' "
               "exonuclease domains; the DNA chains are stripped"),
    "csrc": ([("2src", "autoinhibited"), ("1y57", "active")], "A",
             "c-Src, SH3 + SH2 + kinase; already measured, kept in the "
             "benchmark as the worked example"),
    "abl": ([("2fo0", "autoinhibited")], "A",
            "Abl1, the SAME SH3-SH2-kinase architecture as c-Src: this entry "
            "is the LEAKAGE CONTROL, not an independent case. A model trained "
            "with c-Src in it must not be credited for doing well here."),
}


def read_atoms(path, chain):
    keep, seqres = [], []
    for ln in open(path):
        if ln.startswith("SEQRES") and ln[11] == chain:
            seqres += ln[19:].split()
        if not ln.startswith(("ATOM", "HETATM")):
            continue
        if ln[21] != chain:
            continue
        res, alt = ln[17:20].strip(), ln[16]
        if res in MOD:
            # keep the parent residue's atoms, drop the modification itself
            if ln[12:16].strip() in ("P", "O1P", "O2P", "O3P", "O1P", "OP1",
                                     "OP2", "OP3"):
                continue
            if ln[12:16].strip() == "SE":
                ln = ln[:12] + " SD " + ln[16:]
            parent = next(k for k, v in AA3.items() if v == MOD[res])
            ln = "ATOM  " + ln[6:17] + parent + ln[20:]
        elif res not in AA3:
            continue
        if alt not in (" ", "A"):
            continue
        if ln[76:78].strip() == "H":
            continue
        keep.append(ln[:16] + " " + ln[17:])
    out = []
    for x in seqres:
        if x in AA3:
            out.append(AA3[x])
        elif x in MOD:
            out.append(MOD[x])
        else:
            out.append("X")
    return keep, out


def ca_map(lines):
    return {int(l[22:26]): l[17:20] for l in lines if l[12:16].strip() == "CA"}


def main(argv):
    if len(argv) < 2:
        print(__doc__)
        return 2
    raw, out = argv[0], argv[1]
    os.makedirs(out, exist_ok=True)
    rows = []
    for name, (states, chain, note) in BENCH.items():
        built = []
        for pid, label in states:
            src = os.path.join(raw, pid + ".ent")
            if not os.path.exists(src):
                print("SKIP %-11s %s not fetched" % (name, src))
                built = []
                break
            lines, seq = read_atoms(src, chain)
            if not lines:
                print("SKIP %-11s %s chain %s has no protein atoms" % (name, pid, chain))
                built = []
                break
            dst = os.path.join(out, "%s_%s_%s.pdb" % (name, label, pid))
            open(dst, "w").writelines(lines + ["END\n"])
            built.append((pid, label, dst, lines, seq))
        if not built:
            continue
        # two-state check: same residue types at every shared number
        if len(built) > 1:
            a, b = ca_map(built[0][3]), ca_map(built[1][3])
            shared = sorted(set(a) & set(b))
            bad = [r for r in shared if a[r] != b[r]]
            print("%-11s states share %d numbered residues, %d mismatched"
                  % (name, len(shared), len(bad)))
            if bad or len(shared) < 30:
                print("  REFUSING to treat these as one numbering frame: %s"
                      % bad[:8])
                continue
        seq = "".join(built[0][4])
        if "X" in seq:
            print("  REFUSING %s: SEQRES has a residue we do not map (%d of them)"
                  % (name, seq.count("X")))
            continue
        fa = os.path.join(out, "%s.fasta" % name)
        with open(fa, "w") as f:
            f.write(">%s_%s_chain%s\n" % (name, built[0][0], chain))
            for i in range(0, len(seq), 60):
                f.write(seq[i:i + 60] + "\n")
        # where does the first modelled residue sit in SEQRES? That difference
        # is the --offset for 80_boundaries.py. Found by matching the first 20
        # modelled residues against SEQRES, never taken from the header, which
        # c-Src showed can disagree between two entries of the same protein.
        cm = ca_map(built[0][3])
        nums = sorted(cm)
        probe = "".join(AA3.get(cm[r], "X") for r in nums[:20])
        hits = [i for i in range(len(seq) - len(probe) + 1)
                if seq[i:i + len(probe)] == probe]
        if len(hits) == 1:
            offset = nums[0] - (hits[0] + 1)
            off_s = "%+d" % offset
        else:
            off_s = "AMBIGUOUS(%d matches)" % len(hits)
        rows.append((name, len(states), len(seq), nums[0], nums[-1], off_s, note))
        print("%-11s %d state(s), %d aa, modelled %d-%d, offset %s" % (
            name, len(states), len(seq), nums[0], nums[-1], off_s))
    print("\n## benchmark")
    print("name\tstates\tseqres_len\tmodelled_from\tmodelled_to\toffset")
    for r in rows:
        print("%s\t%d\t%d\t%d\t%d\t%s" % r[:6])
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
