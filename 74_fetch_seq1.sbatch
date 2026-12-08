#!/bin/bash
# seq1 binder design, step 1: fetch + characterize the seq1 target from its crystal
# structure 1GXE (central Ig domain of cardiac MyBP-C), on a COMPUTE NODE. Mirror of
# 67_fetch_target.sbatch (which did seq2/C10 from 8G4L).
#
# seq1 (131 aa) has a DISORDERED insert (~res 41-80 by the AF2 model's pLDDT: that
# stretch sits at 43-55 while the Ig core 21-40 + 81-131 is 75-80). We want to design
# against the ORDERED Ig core, so this job first REPORTS how 1GXE resolves seq1 - which
# residues have density, where the gaps are - before we commit to a receptor/spec.
#
# Usage (submit from ~/rfd so logs/ resolves):
#   cd ~/rfd/scripts && git checkout claude/project-thread-ho43or && git pull
#   cd ~/rfd && sbatch scripts/74_fetch_seq1.sbatch
# Then paste me logs/fetch_seq1_<jobid>.out.
#
# No GPU. gemmi from venv_boltzgen.

#SBATCH --job-name=fetch_seq1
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
WORK="$HOME/rfd/mybpc"
mkdir -p logs "$WORK"
cd "$WORK"
echo "node=$(hostname)  job=${SLURM_JOB_ID}  start=$(date)"

# fetch the crystal structure (1GXE is small -> PDB format is fine); reuse if present
if [ ! -s 1GXE.pdb ]; then
  curl -sSL -o 1GXE.pdb https://files.rcsb.org/download/1GXE.pdb
fi
ls -la 1GXE.pdb

source "$HOME/rfd/venv_boltzgen/bin/activate"
python3 - <<'PY'
import gemmi, sys
SEQ1 = ("EPPKIHLDCPGRIPDTIVVVAGNKLRLDVPISGDPAPTVIWQKAITQGNKAPARPAPDAPEDTGDSDE"
        "WVFDKKLLCETEGRVRVETTKDRSIFTVEGAEKEDEGVYTVTVKNPVGEDQVNLTVKVIDVPD")  # 131 aa

def one(r):
    i = gemmi.find_tabulated_residue(r.name)
    return i.one_letter_code.upper() if i and i.is_amino_acid() else "X"

st = gemmi.read_structure("1GXE.pdb"); st.setup_entities()
m = st[0]

# find the chain holding seq1 (anchor on the first 15 ordered residues)
anchor = SEQ1[:15]
chosen = None
for ch in m:
    poly = ch.get_polymer()
    if len(poly) == 0:
        continue
    reslist = list(poly)
    seq = "".join(one(r) for r in reslist)
    j = seq.find(anchor)
    if j >= 0:
        chosen = (ch, reslist, seq, j)
        break
if chosen is None:
    print("ERROR: seq1 anchor not found; chains present:")
    for ch in m:
        poly = ch.get_polymer()
        if len(poly):
            print(f"  chain {ch.name}: {len(poly)} res, starts {''.join(one(r) for r in list(poly)[:20])}")
    sys.exit(1)

ch, reslist, seq, j = chosen
nums = [r.seqid.num for r in reslist]
print(f"seq1 found in chain {ch.name}; chain has {len(reslist)} resolved residues, "
      f"auth {nums[0]}-{nums[-1]}")
print(f"resolved chain sequence:\n{seq}")

# report gaps (missing residues) in the resolved chain, and how it covers seq1
print("\nauth-number gaps (missing density inside the chain):")
gaps = []
for a, b in zip(nums, nums[1:]):
    if b != a + 1:
        gaps.append((a, b)); print(f"  break: {a} -> {b}  ({b-a-1} residue(s) missing)")
if not gaps:
    print("  none - the chain is contiguous in auth numbering")

# crude coverage of seq1: how many of the 131 seq1 positions are present, contiguously
cov = seq[j:j+len(SEQ1)]
match = sum(x == y for x, y in zip(cov, SEQ1))
print(f"\nvs seq1 (131 aa): {len(cov)} residues aligned from the anchor, {match} identical")
print(f"disordered insert reference (AF2 pLDDT): seq1 positions ~41-80 are the flexible insert")
PY

echo "=== done $(date) ==="
# Judge success by the printed sequence + gap report, not the Slurm state.
