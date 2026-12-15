#!/bin/bash
# Binder footprint on a target + overlap with a region of interest (ROI). Read-only.
# For each AF2-output complex (<design>_af2pred.pdb) it identifies the target chain
# (by sequence match to the chosen target), finds the target residues within CUTOFF A
# of the binder chain, and reports the overlap of that footprint with the ROI.
#
# Two built-in targets (pick with TARGET=):
#   TARGET=c10  (default) - seq2 C10; ROI defaults to the MYOSIN face (72_myosin_contacts).
#   TARGET=seq1           - seq1 central Ig domain; ROI defaults to the FLEXIBLE INSERT 44-80.
#   TARGET=cea5n          - CEACAM5 N-domain (UNP 34-144); ROI defaults to the homodimer face.
# Override ROI with a residue list/ranges (e.g. ROI="44-80,90" ) and ROI_NAME="...".
#
# Usage (submit from ~/rfd):
#   cd ~/rfd && sbatch scripts/73_binder_footprint.sbatch                              # c10 top-3
#   cd ~/rfd && SRCDIR=$HOME/rfd/cplx_out/mybpc_myo DESIGNS= sbatch scripts/73_binder_footprint.sbatch
#   cd ~/rfd && SRCDIR=$HOME/rfd/cplx_out/seq1 DESIGNS= TARGET=seq1 sbatch scripts/73_binder_footprint.sbatch
# Then paste me logs/binder_footprint_<jobid>.out.
#
# No GPU. gemmi from venv_boltzgen. Env: TARGET, ROI, ROI_NAME, DESIGNS (empty=all in SRCDIR),
# SRCDIR, CUTOFF (5.0).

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
DESIGNS="${DESIGNS-mybpc_16 mybpc_01 mybpc_05}"   # no-colon: empty DESIGNS= globs SRCDIR
echo "node=$(hostname)  job=${SLURM_JOB_ID}  cutoff=${CUTOFF:-5.0}  target=${TARGET:-c10}  src=$SRCDIR"

source "$HOME/rfd/venv_boltzgen/bin/activate"
SRCDIR="$SRCDIR" DESIGNS="$DESIGNS" CUTOFF="${CUTOFF:-5.0}" \
TARGET="${TARGET:-c10}" ROI="${ROI:-}" ROI_NAME="${ROI_NAME:-}" SUFFIX="${SUFFIX:-_af2pred.pdb}" python3 - <<'PY'
import gemmi, os, sys
import glob as _glob
CUT = float(os.environ.get("CUTOFF", "5.0"))
# Which files to read. Default = AF2 output. SUFFIX=.pdb reads the DESIGNED poses in
# cplx_in/<set>/ instead, which is a PRE-AF2 filter: it costs no GPU and tells you which
# designs aim somewhere you do not want before you spend a gate-3 slot on them.
SUFFIX = os.environ.get("SUFFIX", "_af2pred.pdb")
SRC = os.environ["SRCDIR"]

# built-in targets: (sequence, default ROI set, default ROI label)
C10 = ("PSFTQPLVNRSVIAGYTAMLCCAVRGSPKPKISWFKNGLDLGEDARFRMFSKQGVLTLEIRKP"
       "CPFDGGIYVCRATNLQGEARCECRLEVRVPQ")
SEQ1 = ("EPPKIHLDCPGRIPDTIVVVAGNKLRLDVPISGDPAPTVIWQKAITQGNKAPARPAPDAPEDTGDSDE"
        "WVFDKKLLCETEGRVRVETTKDRSIFTVEGAEKEDEGVYTVTVKNPVGEDQVNLTVKVID")  # seq1 1-128 (receptor)
# ROI residues are 1-BASED POSITIONS in the target chain (NOT auth numbers): the AF2
# output renumbers the target, so we map footprint residues by chain ORDER instead.
CEA5N = ("AKLTIESTPFNVAEGKEVLLLVHNLPQHLFGYSWYKGERVDGNRQIIGYVIGTQQATPGPAYSGRE"
         "IIYPNASLLIQNIIQNDAGFYTLHVIKSDLVNEEATGQFRVYPEL")  # CEACAM5 N-domain, UNP 34-144
def parse_roi(s):
    out = set()
    for tok in s.replace(" ", "").split(","):
        if not tok:
            continue
        if "-" in tok:
            a, b = tok.split("-"); out.update(range(int(a), int(b) + 1))
        else:
            out.add(int(tok))
    return out

A3B3 = ("LPKPSISSNNSKPVEDKDAVAFTCEPEAQNTTYLWWVNGQSLPVSPRLQLSNGNRTLTLFNVTRNDARAYVCGIQNS"
        "VSANRSDPVTLDVLYGPDTPIISPPDSSYLSGANLNLSCHSASNPSPQYSWRINGIPQQHTQVLFIAKITPNNNGTY"
        "ACFVSNLATGRNNSIVKSITVSA")  # CEACAM5 A3-B3, 8BW0 chain C, UNP 500-676
TARGETS = {
    # C10 myosin face as positions (auth-1180): 4,5,10,13,19,20,21,23,25,28,29,31,43-53(subset),55,61,62,64,66,78
    "c10":  (C10, {4,5,10,13,19,20,21,23,25,28,29,31,43,44,45,46,48,49,50,51,52,53,55,61,62,64,66,78},
             "myosin face"),
    "seq1": (SEQ1, set(range(44, 81)), "flexible insert"),   # seq1 ~44-80 Pro/acidic insert
    # CEACAM5 N-domain (2QSQ chain A, receptor numbered UNP 34-144; position = UNP-33).
    # Default ROI = the crystal homodimer / self-adhesion face. For the glycan check run
    # with ROI="71,82" ROI_NAME="N-glycan Asn104/Asn115".
    # CEACAM5 A3-B3 (receptor UNP 500-676; position = UNP-499). ROI = the GLYCAN SHADOW
    # (within 8 A of any of the 8 sequon Asn), so for this target a HIGH overlap means the
    # design is REJECTED - it would sit under a sugar the pipeline never modelled.
    "cea5a3b3": (A3B3, parse_roi("1-4,7-11,13,16-23,25-26,28-35,42,46-63,66,72-76,78-83,94,"
                                 "100-101,104-107,110-116,129-131,139-143,146-154,157-160,"
                                 "164-168,172-177"), "glycan shadow (REJECT if high)"),
    "cea5n": (CEA5N, {30,31,32,33,34,35,39,40,41,42,45,47,48,49,50,55,57,58,59,60,
                      90,92,93,94,95,96,98,100}, "homodimer face"),
}
TARGET = os.environ.get("TARGET", "c10")
if TARGET not in TARGETS:
    print(f"unknown TARGET={TARGET}; choose from {list(TARGETS)}"); sys.exit(1)
TSEQ, ROI_DEF, ROI_NAME_DEF = TARGETS[TARGET]

ROI = parse_roi(os.environ["ROI"]) if os.environ.get("ROI") else ROI_DEF
ROI_NAME = os.environ.get("ROI_NAME") or ROI_NAME_DEF

DES = os.environ.get("DESIGNS", "").split()
if not DES:
    DES = sorted(os.path.basename(p)[:-len(SUFFIX)]
                 for p in _glob.glob(os.path.join(SRC, "*" + SUFFIX)))
    print(f"(no DESIGNS given; globbed {len(DES)} designs from {SRC})")
print(f"target={TARGET} (len {len(TSEQ)}); ROI={ROI_NAME} ({len(ROI)} residues)")

def one(r):
    i = gemmi.find_tabulated_residue(r.name)
    return i.one_letter_code.upper() if i and i.is_amino_acid() else "X"

stats = []
for d in DES:
    path = os.path.join(SRC, f"{d}{SUFFIX}")
    if not os.path.isfile(path):
        print(f"\n{d}: MISSING {path}"); continue
    st = gemmi.read_structure(path); st.setup_entities()
    m = st[0]
    chains = [(ch, list(ch.get_polymer())) for ch in m if len(ch.get_polymer())]
    def score(res):   # target = the chain whose sequence best matches TSEQ
        s = "".join(one(r) for r in res)
        return sum(a == b for a, b in zip(s, TSEQ))
    chains.sort(key=lambda cp: score(cp[1]), reverse=True)
    (tch, tres), (bch, bres) = chains[0], chains[1]

    ns = gemmi.NeighborSearch(m, st.cell, CUT).populate()
    nums = [r.seqid.num for r in tres]
    hit = {}   # 1-based target POSITION (chain order) -> min dist to binder
    for i, r in enumerate(tres, 1):
        for a in r:
            if a.is_hydrogen():
                continue
            for mk in ns.find_atoms(a.pos, '\0', radius=CUT):
                cra = mk.to_cra(m)
                if cra.chain.name != bch.name or cra.atom.is_hydrogen():
                    continue
                dd = a.pos.dist(cra.atom.pos)
                if dd <= CUT:
                    if i not in hit or dd < hit[i]:
                        hit[i] = dd
    foot = sorted(hit)
    ov = sorted(set(foot) & ROI)
    jac = len(ov) / len(set(foot) | ROI) if foot else 0.0
    frac = len(ov) / len(foot) if foot else 0.0
    stats.append((d, len(foot), len(ov), frac, jac))
    print(f"\n{d}: binder={bch.name}({len(bres)} aa)  target={tch.name}({len(tres)} aa, "
          f"match {score(tres)}/{len(TSEQ)}, target auth {nums[0]}-{nums[-1]})")
    print(f"  binder footprint (target positions, {len(foot)}): " + ",".join(str(n) for n in foot))
    print(f"  overlap with {ROI_NAME}: {len(ov)}/{len(foot)} ({100*frac:.0f}%), Jaccard {jac:.2f}")
    print(f"  overlapping positions: " + (",".join(str(n) for n in ov) if ov else "none"))

if stats:
    print(f"\n==== SUMMARY (ranked by overlap with {ROI_NAME}) ====")
    print(f"{'design':>20} {'foot':>5} {'ov':>4} {'frac%':>6} {'Jaccard':>8}")
    for d, nf, no, fr, ja in sorted(stats, key=lambda s: s[4], reverse=True):
        print(f"{d:>20} {nf:>5} {no:>4} {100*fr:>5.0f}% {ja:>8.2f}")
    n = len(stats)
    mj = sum(s[4] for s in stats) / n
    mf = sum(s[3] for s in stats) / n
    print(f"mean over {n} designs: frac {100*mf:.0f}%, Jaccard {mj:.2f}")
PY
echo "=== done $(date) ==="
