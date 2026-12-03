#!/bin/bash
# Fetch + clean a binder-design TARGET on a COMPUTE NODE (download and parsing
# both via Slurm, never the login node). First use: seq2 = the C10 Ig domain of
# cardiac MyBP-C, from the cryo-EM filament 8G4L (chain that carries the C10
# sequence, residues 505-598). Writes a clean single-chain receptor PDB.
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

# 1) fetch the cryo-EM filament (8G4L is large -> mmCIF only)
curl -sSL -o 8G4L.cif https://files.rcsb.org/download/8G4L.cif
ls -la 8G4L.cif

# 2) find the C10 chain, extract residues 505-598 into a clean receptor PDB
source "$HOME/rfd/venv_boltzgen/bin/activate"
python3 - <<'PY'
import gemmi, sys
PRE = "PSFTQPL"          # start of the seq2 / C10 sequence
LO, HI = 505, 598        # C10 domain residue range in 8G4L
st = gemmi.read_structure("8G4L.cif"); st.setup_entities()
m = st[0]
print(f"8G4L: models={len(st)} chains={len(m)}")
hit = None
for ch in m:
    poly = ch.get_polymer()
    if len(poly) == 0:
        continue
    seq = poly.make_one_letter_sequence()
    if PRE in seq:
        nums = [r.seqid.num for r in poly]
        print(f"  C10-bearing chain {ch.name}: {len(poly)} aa, resnum {min(nums)}-{max(nums)}")
        if hit is None:
            hit = ch
if hit is None:
    print("ERROR: no chain contains the C10 sequence"); sys.exit(1)

out = gemmi.Structure(); out.name = "mybpc_c10"
mo = gemmi.Model("1"); oc = gemmi.Chain("A")
for r in hit:
    info = gemmi.find_tabulated_residue(r.name)
    if LO <= r.seqid.num <= HI and info and info.is_amino_acid():
        oc.add_residue(r)
mo.add_chain(oc); out.add_model(mo); out.setup_entities()
out.write_pdb("mybpc_c10_receptor.pdb")

st2 = gemmi.read_structure("mybpc_c10_receptor.pdb"); st2.setup_entities()
p2 = st2[0][0].get_polymer()
nums2 = [r.seqid.num for r in p2]
print(f"RECEPTOR mybpc_c10_receptor.pdb: {len(p2)} aa, {min(nums2)}-{max(nums2)}")
print("RECEPTOR seq:", p2.make_one_letter_sequence())
PY

echo "=== done $(date) ==="
ls -la "$WORK"/mybpc_c10_receptor.pdb
# Judge success by the receptor file + the printed sequence, not the Slurm state.
