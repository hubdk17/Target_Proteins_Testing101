#!/bin/bash
# VALIDATION #3, step 2 (read-only): where does each designed binder land on C10,
# and does it overlap C10's real MYOSIN-binding face (the 28 residues from 72)?
# A binder that sits ON the myosin face would compete with native filament
# docking (= a mechanistically-defined MyBP-C/myosin inhibitor); one that sits
# elsewhere is a clean non-competing epitope. Either way we want to know.
#
# For each AF2-output complex (cplx_out/mybpc/<design>_af2pred.pdb) we take the
# 94-residue C10 chain as target, find its residues within CUTOFF A of the binder
# chain, map them to C10 auth numbering, and report the overlap with the myosin set.
#
# Usage (submit from ~/rfd):
#   cd ~/rfd && sbatch scripts/73_binder_footprint.sbatch               # baseline top-3
#   # whole aimed pool (DESIGNS empty -> globs every *_af2pred.pdb in SRCDIR):
#   cd ~/rfd && SRCDIR=$HOME/rfd/cplx_out/mybpc_myo DESIGNS= sbatch scripts/73_binder_footprint.sbatch
# Then paste me logs/binder_footprint_<jobid>.out.
#
# No GPU. gemmi from venv_boltzgen. Env: DESIGNS (empty = all in SRCDIR), SRCDIR, CUTOFF (5.0).

#SBATCH --job-name=binder_footprint
#SBATCH --partition=defq
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=00:15:00
#SBATCH --exclude=dgxanode03
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err

set -euo pipefail
cd "$HOME/rfd"
mkdir -p logs
SRCDIR="${SRCDIR:-$HOME/rfd/cplx_out/mybpc}"
# no-colon default: keep the baseline top-3 only when DESIGNS is UNSET; an empty
# DESIGNS= means "glob every *_af2pred.pdb in SRCDIR" (handled in python below).
DESIGNS="${DESIGNS-mybpc_16 mybpc_01 mybpc_05}"
echo "node=$(hostname)  job=${SLURM_JOB_ID}  cutoff=${CUTOFF:-5.0}  src=$SRCDIR"

source "$HOME/rfd/venv_boltzgen/bin/activate"
SRCDIR="$SRCDIR" DESIGNS="$DESIGNS" CUTOFF="${CUTOFF:-5.0}" python3 - <<'PY'
import gemmi, os, sys
import glob as _glob
CUT = float(os.environ.get("CUTOFF", "5.0"))
SRC = os.environ["SRCDIR"]
DES = os.environ.get("DESIGNS", "").split()
if not DES:   # empty -> score every AF2 output in SRCDIR
    DES = sorted(os.path.basename(p)[:-len("_af2pred.pdb")]
                 for p in _glob.glob(os.path.join(SRC, "*_af2pred.pdb")))
    print(f"(no DESIGNS given; globbed {len(DES)} designs from {SRC})")

# C10's real myosin-binding face (auth), from 72_myosin_contacts (all 5 contacts = Myosin-7)
MYO = {1184,1185,1190,1193,1199,1200,1201,1203,1205,1208,1209,1211,1223,1224,1225,
       1226,1228,1229,1230,1231,1232,1233,1235,1241,1242,1244,1246,1258}

SEQ2 = ("PSFTQPLVNRSVIAGYTAMLCCAVRGSPKPKISWFKNGLDLGEDARFRMFSKQGVLTLEIRKP"
        "CPFDGGIYVCRATNLQGEARCECRLEVRVPQ")

def one(r):
    i = gemmi.find_tabulated_residue(r.name)
    return i.one_letter_code.upper() if i and i.is_amino_acid() else "X"

stats = []   # (design, footprint_size, overlap, frac, jac)
for d in DES:
    path = os.path.join(SRC, f"{d}_af2pred.pdb")
    if not os.path.isfile(path):
        print(f"\n{d}: MISSING {path}"); continue
    st = gemmi.read_structure(path); st.setup_entities()
    m = st[0]
    chains = [(ch, list(ch.get_polymer())) for ch in m if len(ch.get_polymer())]
    # target = the chain whose sequence best matches C10; binder = the other
    def score(res):
        s = "".join(one(r) for r in res)
        return sum(a == b for a, b in zip(s, SEQ2))
    chains.sort(key=lambda cp: score(cp[1]), reverse=True)
    (tch, tres), (bch, bres) = chains[0], chains[1]
    # map target residue -> C10 auth: use auth num if already in 1181.. else offset by position
    tnums = [r.seqid.num for r in tres]
    if min(tnums) >= 1181:
        to_auth = {r.seqid.num: r.seqid.num for r in tres}
    else:
        to_auth = {r.seqid.num: 1181 + i for i, r in enumerate(tres)}

    ns = gemmi.NeighborSearch(m, st.cell, CUT).populate()
    hit = {}   # target auth -> min dist to binder
    for r in tres:
        for a in r:
            if a.is_hydrogen():
                continue
            for mk in ns.find_atoms(a.pos, '\0', radius=CUT):
                cra = mk.to_cra(m)
                if cra.chain.name != bch.name or cra.atom.is_hydrogen():
                    continue
                dd = a.pos.dist(cra.atom.pos)
                if dd <= CUT:
                    au = to_auth[r.seqid.num]
                    if au not in hit or dd < hit[au]:
                        hit[au] = dd
    foot = sorted(hit)
    ov = sorted(set(foot) & MYO)
    jac = len(ov) / len(set(foot) | MYO) if foot else 0.0
    frac = len(ov) / len(foot) if foot else 0.0
    stats.append((d, len(foot), len(ov), frac, jac))
    print(f"\n{d}: binder={bch.name}({len(bres)} aa)  target={tch.name}({len(tres)} aa, "
          f"C10 match {score(tres)}/94)")
    print(f"  binder footprint on C10 ({len(foot)} res): " + ",".join(str(n) for n in foot))
    print(f"  overlap with myosin face: {len(ov)}/{len(foot)} footprint residues "
          f"({100*frac:.0f}%), Jaccard {jac:.2f}")
    print(f"  overlapping residues: " + (",".join(str(n) for n in ov) if ov else "none"))

# summary across the pool, ranked by myosin-face overlap (Jaccard)
if stats:
    print("\n==== SUMMARY (ranked by Jaccard vs myosin face) ====")
    print(f"{'design':>20} {'foot':>5} {'ov':>4} {'frac%':>6} {'Jaccard':>8}")
    for d, nf, no, fr, ja in sorted(stats, key=lambda s: s[4], reverse=True):
        print(f"{d:>20} {nf:>5} {no:>4} {100*fr:>5.0f}% {ja:>8.2f}")
    n = len(stats)
    mj = sum(s[4] for s in stats) / n
    mf = sum(s[3] for s in stats) / n
    print(f"mean over {n} designs: frac {100*mf:.0f}%, Jaccard {mj:.2f}  "
          f"(whole-surface baseline was ~0.12-0.17)")
PY
echo "=== done $(date) ==="
