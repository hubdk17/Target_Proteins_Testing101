#!/bin/bash
# GATE-3 ORTHOGONAL CHECK: PyRosetta REF15 interface energy on AF2-OUTPUT complexes,
# via pub/scripts/90_interface_energy.py, run in the AF2 container (PyRosetta lives in
# venv_af2). Score the *_af2pred.pdb OUTPUTS (full side chains), never the backbone-only
# inputs. Read the SIGN and the RANK across designs, NOT the magnitude. CPU only, no --gres.
#
#   # 1) PROBE first (seconds): prints the pose/chain/residue checks + API, then exits
#   PROBE=1 DESIGNS="mybpc_16" sbatch scripts/70_iface_energy.sbatch
#   # 2) real run on the AF2 top-3 (does Rosetta agree mybpc_16 > 01/05?)
#   DESIGNS="mybpc_16 mybpc_01 mybpc_05" sbatch scripts/70_iface_energy.sbatch
#
# Env: SRCDIR (default ~/rfd/cplx_out/mybpc), DESIGNS (af2pred basenames w/o _af2pred.pdb),
#      PROBE (1 = probe+exit).

#SBATCH --job-name=iface
#SBATCH --partition=defq
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --exclude=dgxanode03
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err

set -uo pipefail
IMAGE=/home/hpc_apps/nvidia+pytorch+25.04-py3.sqsh
PROBE="${PROBE:-}"
SRCDIR="${SRCDIR:-$HOME/rfd/cplx_out/mybpc}"
DESIGNS="${DESIGNS:-mybpc_16 mybpc_01 mybpc_05}"

test -f "$HOME/rfd/pub/scripts/90_interface_energy.py" || { echo "90_interface_energy.py missing (cd ~/rfd/pub && git pull)"; exit 1; }
test -f "$HOME/rfd/venv_af2/bin/activate" || { echo "venv_af2 missing"; exit 1; }

REL="${SRCDIR#$HOME/rfd/}"           # e.g. cplx_out/mybpc
ARGS=""
for d in $DESIGNS; do
  f="$SRCDIR/${d}_af2pred.pdb"
  test -f "$f" || { echo "missing $f"; exit 1; }
  ARGS="$ARGS /workspace/rfd/${REL}/${d}_af2pred.pdb"
done

echo "node=$(hostname)  job=$SLURM_JOB_ID  probe=${PROBE:-0}"
echo "designs:$ARGS"

INNER="$HOME/rfd/_run_iface_mybpc.sh"
{
  echo 'source /workspace/rfd/venv_af2/bin/activate'
  echo 'cd /workspace/rfd/pub'
  echo "PROBE='$PROBE' python scripts/90_interface_energy.py$ARGS"
} > "$INNER"
echo "=== inner ==="; cat "$INNER"; echo "============="

srun --container-image="$IMAGE" \
     --container-mounts="/home/$USER:/workspace" \
     --container-workdir=/workspace \
     bash "/workspace/rfd/_run_iface_mybpc.sh"

echo "=== done ==="
