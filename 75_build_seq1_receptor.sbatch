#!/bin/bash
# seq1 binder design, step 2: build the receptor from the already-fetched 1GXE.pdb.
# 1GXE chain A resolves seq1 contiguously (auth 1-130 = "RQ" + seq1 positions 1-128;
# the flexible Pro/acidic insert IS modelled in the crystal, no gap). We extract the
# seq1-matching residues and RENUMBER them to seq1 positions 1..128, so every later
# step (hotspots, gate-3, footprint) speaks seq1 coordinates and the flexible insert
# is simply seq1 ~44-80.
#
# Usage (submit from ~/rfd):
#   cd ~/rfd/scripts && git checkout claude/project-thread-ho43or && git pull
#   cd ~/rfd && sbatch scripts/75_build_seq1_receptor.sbatch
# Then paste me logs/build_seq1_receptor_<jobid>.out.
#
# No GPU. gemmi from venv_boltzgen.

#SBATCH --job-name=build_seq1_receptor
#SBATCH --partition=defq
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=00:10:00
#SBATCH --exclude=dgxanode03
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err

set -euo pipefail
WORK="$HOME/rfd/mybpc"
mkdir -p logs "$WORK"
cd "$WORK"
echo "node=$(hostname)  job=${SLURM_JOB_ID}"

test -s 1GXE.pdb || { echo "1GXE.pdb missing - run 74_fetch_seq1.sbatch first"; exit 1; }

source "$HOME/rfd/venv_boltzgen/bin/activate"
python3 - <<'PY'
import gemmi, sys
SEQ1 = ("EPPKIHLDCPGRIPDTIVVVAGNKLRLDVPISGDPAPTVIWQKAITQGNKAPARPAPDAPEDTGDSDE"
        "WVFDKKLLCETEGRVRVETTKDRSIFTVEGAEKEDEGVYTVTVKNPVGEDQVNLTVKVIDVPD")

def one(r):
    i = gemmi.find_tabulated_residue(r.name)
    return i.one_letter_code.upper() if i and i.is_amino_acid() else "X"

st = gemmi.read_structure("1GXE.pdb"); st.setup_entities()
m = st[0]
anchor = SEQ1[:15]
chosen = None
for ch in m:
    poly = ch.get_polymer()
    if not len(poly):
        continue
    reslist = list(poly)
    seq = "".join(one(r) for r in reslist)
    j = seq.find(anchor)
    if j >= 0:
        chosen = (ch, reslist, j); break
if chosen is None:
    print("ERROR: seq1 anchor not found"); sys.exit(1)

ch, reslist, j = chosen
seg = reslist[j:]                         # from seq1 pos 1 to the end of resolved density
segseq = "".join(one(r) for r in seg)
print(f"extracting chain {ch.name} from anchor: {len(seg)} residues")
print(f"match to seq1[:{len(seg)}]: {segseq == SEQ1[:len(seg)]}")

out = gemmi.Structure(); out.name = "seq1_core"
mo = gemmi.Model("1"); oc = gemmi.Chain("A")
for i, r in enumerate(seg, start=1):       # renumber to seq1 positions 1..N
    r.seqid = gemmi.SeqId(i, ' ')
    oc.add_residue(r)
mo.add_chain(oc); out.add_model(mo); out.setup_entities()
out.write_pdb("seq1_receptor.pdb")

chk = gemmi.read_structure("seq1_receptor.pdb"); chk.setup_entities()
p = chk[0][0].get_polymer(); n = [r.seqid.num for r in p]
print(f"RECEPTOR seq1_receptor.pdb: {len(p)} aa, residues {n[0]}-{n[-1]}, chain A")
print("flexible Pro/acidic insert (avoid in analysis): seq1 ~44-80")
PY

echo "=== done ==="
ls -la "$WORK/seq1_receptor.pdb"
