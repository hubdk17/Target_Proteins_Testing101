#!/bin/bash
# seq1 binder design, TRIM step: build a receptor of the ordered Ig CORE only, with the
# flexible Pro/acidic insert removed. The whole-surface run on the full fold failed (0/20)
# because the floppy insert makes AF2 unsure of seq1's own structure (plddt_target ~68,
# pae_target ~12), capping any interface. From the 1GXE crystal CA-burial profile the insert
# is an exposed excursion over seq1 positions ~48-82 (burial 5-9) flanked by packed core
# (pos 47 and 83+). We remove 48-82 and keep 1-47 + 83-128, RENUMBERED contiguously 1..93.
#
# Core->seq1 position map (for interpreting any hit later):
#   core 1-47  == seq1 1-47
#   core 48-93 == seq1 83-128
#
# Usage (submit from ~/rfd):
#   cd ~/rfd/scripts && git checkout claude/project-thread-ho43or && git pull
#   cd ~/rfd && sbatch scripts/76_build_seq1_core.sbatch
# Then paste me logs/build_seq1_core_<jobid>.out.
#
# No GPU. gemmi from venv_boltzgen. Env: DROP_LO (48), DROP_HI (82) overridable.

#SBATCH --job-name=build_seq1_core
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
echo "node=$(hostname)  job=${SLURM_JOB_ID}  drop=${DROP_LO:-48}-${DROP_HI:-82}"

test -s seq1_receptor.pdb || { echo "seq1_receptor.pdb missing - run 75 first"; exit 1; }

source "$HOME/rfd/venv_boltzgen/bin/activate"
DROP_LO="${DROP_LO:-48}" DROP_HI="${DROP_HI:-82}" python3 - <<'PY'
import gemmi, os
LO = int(os.environ.get("DROP_LO", "48"))
HI = int(os.environ.get("DROP_HI", "82"))

st = gemmi.read_structure("seq1_receptor.pdb"); st.setup_entities()
ch = st[0][0]
kept = [r for r in ch.get_polymer() if not (LO <= r.seqid.num <= HI)]
dropped = [r.seqid.num for r in ch.get_polymer() if LO <= r.seqid.num <= HI]
print(f"input {len(list(ch.get_polymer()))} res; dropping seq1 {LO}-{HI} ({len(dropped)} res); "
      f"keeping {len(kept)}")

out = gemmi.Structure(); out.name = "seq1_core"
mo = gemmi.Model("1"); oc = gemmi.Chain("A")
for i, r in enumerate(kept, start=1):   # renumber contiguously 1..N
    r.seqid = gemmi.SeqId(i, ' ')
    oc.add_residue(r)
mo.add_chain(oc); out.add_model(mo); out.setup_entities()
out.write_pdb("seq1_core_receptor.pdb")

chk = gemmi.read_structure("seq1_core_receptor.pdb"); chk.setup_entities()
p = chk[0][0].get_polymer(); n = [r.seqid.num for r in p]

def one(r):
    i = gemmi.find_tabulated_residue(r.name)
    return i.one_letter_code.upper() if i and i.is_amino_acid() else "X"
print(f"CORE RECEPTOR seq1_core_receptor.pdb: {len(p)} aa, residues {n[0]}-{n[-1]}, chain A")
print("core sequence:\n" + "".join(one(r) for r in p))
print("map: core 1-47 == seq1 1-47 ; core 48.. == seq1 83..")
PY

echo "=== done ==="
ls -la "$WORK/seq1_core_receptor.pdb"
