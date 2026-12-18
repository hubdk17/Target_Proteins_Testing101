#!/bin/bash
# Run 71_iface_score.py (target-agnostic PyRosetta REF15 interface energy) in the
# AF2 container, on binder/target AF2-output complexes. CPU only (no --gres).
#
#   DESIGNS="mybpc_16 mybpc_01 mybpc_05" sbatch scripts/71_iface_score.sbatch
#
# Env: SRCDIR (default ~/rfd/cplx_out/mybpc), DESIGNS (af2pred basenames), RELAX (default 1).

#SBATCH --job-name=ifscore
#SBATCH --partition=defq
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=01:30:00
#SBATCH --exclude=dgxanode03
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err

set -uo pipefail
# REPO: which clone of this repo to run helper scripts from. Each workstream should use
# its own clone (a sibling thread's checkout between submit and run can delete the file
# mid-job); default is the shared one so other threads are unaffected.
REPO="${REPO:-$HOME/rfd/scripts}"
IMAGE=/home/hpc_apps/nvidia+pytorch+25.04-py3.sqsh
SRCDIR="${SRCDIR:-$HOME/rfd/cplx_out/mybpc}"
DESIGNS="${DESIGNS:-mybpc_16 mybpc_01 mybpc_05}"
RELAX="${RELAX:-1}"

test -f "$REPO/71_iface_score.py" || { echo "71_iface_score.py missing (git pull?)"; exit 1; }
test -f "$HOME/rfd/venv_af2/bin/activate" || { echo "venv_af2 missing"; exit 1; }

REL="${SRCDIR#$HOME/rfd/}"
ARGS=""
for d in $DESIGNS; do
  f="$SRCDIR/${d}_af2pred.pdb"
  test -f "$f" || { echo "missing $f"; exit 1; }
  ARGS="$ARGS /workspace/rfd/${REL}/${d}_af2pred.pdb"
done

echo "node=$(hostname)  job=$SLURM_JOB_ID  relax=$RELAX"
echo "designs:$ARGS"

INNER="$HOME/rfd/_run_ifscore_mybpc.sh"
{
  echo 'source /workspace/rfd/venv_af2/bin/activate'
  echo "RELAX='$RELAX' python /workspace/rfd/${REPO#$HOME/rfd/}/71_iface_score.py$ARGS"
} > "$INNER"
echo "=== inner ==="; cat "$INNER"; echo "============="

srun --container-image="$IMAGE" \
     --container-mounts="/home/$USER:/workspace" \
     --container-workdir=/workspace \
     bash "/workspace/rfd/_run_ifscore_mybpc.sh"

echo "=== done ==="
