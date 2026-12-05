#!/bin/bash
# VALIDATION #3, step 1 (read-only): find which residues of the C10 Ig domain
# actually contact its neighbours in the 8G4L cardiac thick-filament assembly,
# so we can aim a hotspot-guided BoltzGen batch at the REAL biological face
# (the myosin side) instead of the whole surface.
#
# For every heavy atom of C10 (chain located BY SEQUENCE, as in 67) we find
# heavy atoms of every OTHER chain within CUTOFF A, then report, per contacting
# chain: that chain's size (so we can tell the long myosin heavy chain from the
# short light chains / MyBP-C / titin) and the set of C10 residues it touches.
# The C10 auth numbers it prints are the receptor-PDB numbers BoltzGen hotspots
# use (mybpc_c10_receptor.pdb keeps auth 1181-1274).
#
# Usage (submit from ~/rfd so logs/ resolves):
#   cd ~/rfd && sbatch scripts/72_myosin_contacts.sbatch
# Then paste me logs/myosin_contacts_<jobid>.out.
#
# No GPU. Uses gemmi from venv_boltzgen. CUTOFF env overrides the 5.0 A default.

#SBATCH --job-name=myosin_contacts
#SBATCH --partition=defq
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=00:25:00
#SBATCH --exclude=dgxanode03
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err

set -euo pipefail
WORK="$HOME/rfd/mybpc"
mkdir -p logs "$WORK"
cd "$WORK"
echo "node=$(hostname)  job=${SLURM_JOB_ID}  start=$(date)  cutoff=${CUTOFF:-5.0}"

# reuse the filament mmCIF already fetched by 67; fetch on the node if missing
if [ ! -s 8G4L.cif ]; then
  curl -sSL -o 8G4L.cif https://files.rcsb.org/download/8G4L.cif
fi
ls -la 8G4L.cif

source "$HOME/rfd/venv_boltzgen/bin/activate"
CUTOFF="${CUTOFF:-5.0}" python3 - <<'PY'
import gemmi, os, sys
from collections import defaultdict

CUT = float(os.environ.get("CUTOFF", "5.0"))
SEQ2 = ("PSFTQPLVNRSVIAGYTAMLCCAVRGSPKPKISWFKNGLDLGEDARFRMFSKQGVLTLEIRKP"
        "CPFDGGIYVCRATNLQGEARCECRLEVRVPQ")   # seq2 / C10, 94 aa

def one(r):
    info = gemmi.find_tabulated_residue(r.name)
    return info.one_letter_code.upper() if info and info.is_amino_acid() else "X"

st = gemmi.read_structure("8G4L.cif"); st.setup_entities()
model = st[0]

# locate C10 by sequence anchor (same logic as 67_fetch_target)
c10_chain = None
for ch in model:
    poly = ch.get_polymer()
    if len(poly) == 0:
        continue
    reslist = list(poly)
    seq = "".join(one(r) for r in reslist)
    j = seq.find(SEQ2[:20])
    if j >= 0:
        c10_chain = ch.name
        seg = reslist[j:j + len(SEQ2)]
        c10_nums = set(r.seqid.num for r in seg)
        print(f"C10 = chain {ch.name}, auth {seg[0].seqid.num}-{seg[-1].seqid.num} ({len(seg)} res)")
        break
if c10_chain is None:
    print("ERROR: C10 not found"); sys.exit(1)

# per-chain polymer size, to label myosin (long) vs light chains / MyBP-C / titin
chain_len = {}
for ch in model:
    poly = ch.get_polymer()
    chain_len[ch.name] = len(poly)

# neighbour search over the whole model; query only C10 heavy atoms
ns = gemmi.NeighborSearch(model, st.cell, CUT).populate()

# contacts[partner_chain] = { c10_auth_resnum : min_dist }
contacts = defaultdict(dict)
pair_atoms = defaultdict(int)   # raw heavy-atom contact count per partner chain

for ch in model:
    if ch.name != c10_chain:
        continue
    for res in ch:
        if res.seqid.num not in c10_nums:
            continue
        for atom in res:
            if atom.is_hydrogen():
                continue
            for mark in ns.find_atoms(atom.pos, '\0', radius=CUT):
                cra = mark.to_cra(model)
                if cra.chain.name == c10_chain:
                    continue
                if cra.atom.is_hydrogen():
                    continue
                d = atom.pos.dist(cra.atom.pos)
                if d > CUT:
                    continue
                pc = cra.chain.name
                pair_atoms[pc] += 1
                prev = contacts[pc].get(res.seqid.num)
                if prev is None or d < prev:
                    contacts[pc][res.seqid.num] = d

if not contacts:
    print(f"No inter-chain contacts within {CUT} A (C10 may be a free end in this assembly).")
    sys.exit(0)

print(f"\nC10 contacting chains within {CUT} A (ranked by heavy-atom contacts):")
print(f"{'chain':>6} {'chainLen':>9} {'atomContacts':>13} {'C10 residues':>13}")
for pc in sorted(pair_atoms, key=pair_atoms.get, reverse=True):
    print(f"{pc:>6} {chain_len.get(pc,0):>9} {pair_atoms[pc]:>13} {len(contacts[pc]):>13}")

# the union of C10 residues that touch the LONGEST contacting chain = myosin face
longest = max(pair_atoms, key=lambda c: chain_len.get(c, 0))
print(f"\nLongest contacting chain = {longest} ({chain_len.get(longest,0)} res) -> myosin heavy chain candidate")
res_sorted = sorted(contacts[longest].items())
auth = [n for n, _ in res_sorted]
print(f"C10 residues contacting {longest} ({len(auth)}): " +
      ",".join(f"{n}({d:.1f})" for n, d in res_sorted))
# also as receptor-local positions (auth-1180 => 1..94) for sanity
print("same, seq2-relative (1..94): " + ",".join(str(n - 1180) for n in auth))

# union across ALL contacting chains = full buried face
allres = sorted(set().union(*[set(c.keys()) for c in contacts.values()]))
print(f"\nUnion of C10 contact residues across all neighbours ({len(allres)}): " +
      ",".join(str(n) for n in allres))
PY

echo "=== done $(date) ==="
# Judge success by the printed contact table, not the Slurm state.
