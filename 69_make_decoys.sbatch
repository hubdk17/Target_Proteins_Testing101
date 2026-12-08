#!/bin/bash
# NEGATIVE CONTROL for the one gate-3 passer (mybpc_16). Build three binder+C10
# complexes that share mybpc_16's binder BACKBONE and docking pose and differ ONLY
# in the binder sequence:
#   00real  - mybpc_16's real designed sequence  (positive)
#   01scram - the same residues, order shuffled   (same composition, wrong order)
#   02rand  - a uniformly random sequence         (random composition)
# The binder is reduced to backbone (N,CA,C,O) so AF2 rebuilds side chains from the
# sequence alone - this is the same input shape as the RFdiffusion->MPNN->AF2 flow.
# Score all three (3x, pinned node) with gate-3: if the scrambled/random decoys
# also land near mybpc_16's 8.84, the gate reads "foldable", not "binds".
# Runs on a COMPUTE NODE (processing). CPU only.
#
# Usage (submit from ~/rfd):
#   cd ~/rfd/scripts && git checkout claude/project-thread-ho43or && git pull
#   cd ~/rfd && sbatch scripts/69_make_decoys.sbatch                       # mybpc_16 (default)
#   cd ~/rfd && SRC=$HOME/rfd/cplx_in/seq1core/seq1core_03.pdb CTLSET=seq1core_ctrl \
#     sbatch scripts/69_make_decoys.sbatch                                 # seq1core_03
# Then paste me logs/make_decoys_<jobid>.out.
#
# Env: SRC (source complex PDB, default mybpc_16), CTLSET (control set name ->
#   cplx_in/$CTLSET + inputs/$CTLSET.tsv, default mybpc_ctrl).

#SBATCH --job-name=make_decoys
#SBATCH --partition=defq
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=00:10:00
#SBATCH --exclude=dgxanode03
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err

set -uo pipefail
source "$HOME/rfd/venv_boltzgen/bin/activate"
cd "$HOME/rfd"
echo "node=$(hostname)  job=$SLURM_JOB_ID"

SRC="${SRC:-$HOME/rfd/cplx_in/mybpc/mybpc_16.pdb}" CTLSET="${CTLSET:-mybpc_ctrl}" python3 - <<'PY'
import gemmi, os, random
random.seed(42)
AA3 = ['ALA','ARG','ASN','ASP','CYS','GLN','GLU','GLY','HIS','ILE',
       'LEU','LYS','MET','PHE','PRO','SER','THR','TRP','TYR','VAL']
BB = {'N','CA','C','O'}
CTLSET = os.environ.get('CTLSET', 'mybpc_ctrl')
src = os.environ.get('SRC', os.path.expanduser('~/rfd/cplx_in/mybpc/mybpc_16.pdb'))
print('source complex: %s  ctlset: %s' % (src, CTLSET))
st = gemmi.read_structure(src); m = st[0]
ch = list(m)
binder, target = ch[0], ch[1]          # converter wrote binder FIRST
bres = list(binder)
orig = [r.name for r in bres]
scram = orig[:]; random.shuffle(scram)
rand = [random.choice(AA3) for _ in bres]
print('binder chain %s (%d res), target chain %s (%d res)'
      % (binder.name, len(bres), target.name, len(list(target))))

outdir = os.path.expanduser('~/rfd/cplx_in/%s' % CTLSET)
os.makedirs(outdir, exist_ok=True)

def build(names, tag):
    out = gemmi.Structure(); out.add_model(gemmi.Model('1')); om = out[0]
    nb = gemmi.Chain(binder.name)                 # binder FIRST, backbone only
    for r, nm in zip(bres, names):
        nr = gemmi.Residue(); nr.name = nm; nr.seqid = r.seqid
        for at in r:
            if at.name in BB:
                nr.add_atom(at)
        nb.add_residue(nr)
    om.add_chain(nb)
    nt = gemmi.Chain(target.name)                 # target second, unchanged
    for r in target:
        nt.add_residue(r)
    om.add_chain(nt)
    out.setup_entities()
    p = os.path.join(outdir, '%s_%s.pdb' % (CTLSET, tag))
    out.write_pdb(p)
    print('  wrote %s' % os.path.basename(p))

build(orig, '00real')
build(scram, '01scram')
build(rand, '02rand')

tsv = os.path.expanduser('~/rfd/inputs/%s.tsv' % CTLSET)
os.makedirs(os.path.dirname(tsv), exist_ok=True)
open(tsv, 'w').write('%s\tcontrol\t-\t-\t-\t-\n' % CTLSET)
print('table %s' % tsv)
PY

echo "=== done ==="
CTLSET="${CTLSET:-mybpc_ctrl}"
ls -la "$HOME/rfd/cplx_in/$CTLSET" 2>/dev/null
