#!/bin/bash
# Fetch + clean a binder-design TARGET on a COMPUTE NODE (download and parsing
# both via Slurm, never the login node). First use: seq2 = the C10 Ig domain of
# cardiac MyBP-C, from the cryo-EM filament 8G4L. We locate C10 BY SEQUENCE (the
# filament numbers the MyBP-C chain 658-1274, so a fixed residue window is wrong)
# and extract exactly those 94 residues into a clean single-chain receptor PDB.
#
# Usage (submit from ~/rfd so logs/ resolves):
#   cd ~/rfd && sbatch scripts/67_fetch_target.sbatch
# Then paste me logs/fetch_target_<jobid>.out.
#
# No GPU. Uses gemmi from venv_boltzgen to parse the (large) cif and extract.

#SBATCH --job-name=fetch_target
#SBATCH --partition=defq
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=00:20:00
#SBATCH --exclude=dgxanode03
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err

set -euo pipefail
WORK="$HOME/rfd/mybpc"
mkdir -p logs "$WORK"
cd "$WORK"
echo "node=$(hostname)  job=${SLURM_JOB_ID}  start=$(date)"

# 1) fetch the cryo-EM filament (8G4L is large -> mmCIF only); reuse if present
if [ ! -s 8G4L.cif ]; then
  curl -sSL -o 8G4L.cif https://files.rcsb.org/download/8G4L.cif
fi
ls -la 8G4L.cif

# 2) find C10 by its sequence, extract exactly those residues into a receptor PDB
source "$HOME/rfd/venv_boltzgen/bin/activate"
python3 - <<'PY'
import gemmi, sys
SEQ2 = ("PSFTQPLVNRSVIAGYTAMLCCAVRGSPKPKISWFKNGLDLGEDARFRMFSKQGVLTLEIRKP"
        "CPFDGGIYVCRATNLQGEARCECRLEVRVPQ")   # the seq2 / C10 domain, 94 aa

def one(r):
    info = gemmi.find_tabulated_residue(r.name)
    return info.one_letter_code.upper() if info and info.is_amino_acid() else "X"

st = gemmi.read_structure("8G4L.cif"); st.setup_entities()
m = st[0]
chosen = None
for ch in m:
    poly = ch.get_polymer()
    if len(poly) == 0:
        continue
    reslist = list(poly)
    seq = "".join(one(r) for r in reslist)
    j = seq.find(SEQ2[:20])            # anchor on the first 20 residues
    if j >= 0:
        chosen = (ch, reslist, j)
        break
if chosen is None:
    print("ERROR: C10 sequence not found in any chain"); sys.exit(1)

ch, reslist, j = chosen
seg = reslist[j:j + len(SEQ2)]
segseq = "".join(one(r) for r in seg)
nums = [r.seqid.num for r in seg]
print(f"C10 found in chain {ch.name} at seq index {j}")
print(f"auth residues {nums[0]}-{nums[-1]}  ({len(seg)} res)")
print(f"exact sequence match to seq2: {segseq == SEQ2}")
print(f"segseq: {segseq}")

out = gemmi.Structure(); out.name = "mybpc_c10"
mo = gemmi.Model("1"); oc = gemmi.Chain("A")
for r in seg:
    oc.add_residue(r)
mo.add_chain(oc); out.add_model(mo); out.setup_entities()
out.write_pdb("mybpc_c10_receptor.pdb")

st2 = gemmi.read_structure("mybpc_c10_receptor.pdb"); st2.setup_entities()
p2 = st2[0][0].get_polymer()
n2 = [r.seqid.num for r in p2]
print(f"RECEPTOR mybpc_c10_receptor.pdb: {len(p2)} aa, {n2[0]}-{n2[-1]}")
PY

echo "=== done $(date) ==="
ls -la "$WORK"/mybpc_c10_receptor.pdb
# Judge success by the receptor file + the printed sequence, not the Slurm state.
