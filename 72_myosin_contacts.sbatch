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

# per-chain polymer size
chain_len = {}
for ch in model:
    poly = ch.get_polymer()
    chain_len[ch.name] = len(poly)

# map each chain to its MOLECULE NAME from the mmCIF (never guess from length):
# auth_asym_id -> label_entity_id -> _entity.pdbx_description
doc = gemmi.cif.read("8G4L.cif"); block = doc.sole_block()
ent_desc = dict(zip(block.find_loop("_entity.id"),
                    block.find_loop("_entity.pdbx_description")))
chain2desc = {}
for row in block.find("_atom_site.", ["auth_asym_id", "label_entity_id"]):
    if row[0] not in chain2desc:
        chain2desc[row[0]] = ent_desc.get(row[1], f"entity {row[1]}")
def mol(c):
    return chain2desc.get(c, "?")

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
print(f"{'chain':>6} {'len':>5} {'atomContacts':>13} {'nRes':>5}  molecule")
for pc in sorted(pair_atoms, key=pair_atoms.get, reverse=True):
    print(f"{pc:>6} {chain_len.get(pc,0):>5} {pair_atoms[pc]:>13} {len(contacts[pc]):>5}  {mol(pc)}")

print("\nC10 residues contacting each chain (auth numbering):")
for pc in sorted(pair_atoms, key=pair_atoms.get, reverse=True):
    rs = sorted(contacts[pc])
    print(f"  {pc} [{mol(pc)}]: " + ",".join(str(n) for n in rs))

# identify the MYOSIN face by molecule description, NOT by chain length
mys = [pc for pc in pair_atoms if "myosin" in mol(pc).lower()]
if mys:
    myres = sorted(set().union(*[set(contacts[pc]) for pc in mys]))
    print(f"\nMYOSIN-contacting C10 residues ({len(myres)} res; chains {','.join(mys)}):")
    print("  auth:          " + ",".join(str(n) for n in myres))
    print("  seq2-relative: " + ",".join(str(n - 1180) for n in myres))
else:
    dom = max(pair_atoms, key=pair_atoms.get)
    print(f"\nNo chain described as 'myosin' contacts C10 within {CUT} A.")
    print(f"Dominant partner = {dom} [{mol(dom)}], {pair_atoms[dom]} atom contacts.")

allres = sorted(set().union(*[set(c.keys()) for c in contacts.values()]))
print(f"\nUnion of C10 contact residues across all neighbours ({len(allres)}): " +
      ",".join(str(n) for n in allres))
PY

echo "=== done $(date) ==="
# Judge success by the printed contact table, not the Slurm state.
