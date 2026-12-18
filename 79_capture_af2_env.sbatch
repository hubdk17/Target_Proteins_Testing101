#!/bin/bash
# STEP 0 of making gate 3 transferable: capture everything needed to rebuild venv_af2 and the
# AF2 initial-guess code EXACTLY, into the repo, so the gate does not live only on bcmnode1.
# Writes to $REPO/env/. Nothing is rebuilt and nothing is deleted - this only reads and copies.
# CPU only; runs inside the AF2 container because the venv was built there.
#
#   cd ~/rfd && REPO=$HOME/rfd/scripts_onco sbatch scripts_onco/79_capture_af2_env.sbatch
# Then on the login node: git -C ~/rfd/scripts_onco add env && git commit && git push

#SBATCH --job-name=capture_af2
#SBATCH --partition=defq
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=00:20:00
#SBATCH --exclude=dgxanode03
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err

set -uo pipefail
IMAGE=/home/hpc_apps/nvidia+pytorch+25.04-py3.sqsh
REPO="${REPO:-$HOME/rfd/scripts}"
OUT="$REPO/env"
mkdir -p "$OUT"
echo "node=$(hostname)  job=$SLURM_JOB_ID  writing to $OUT"

# --- things readable without the container ---
DL="$HOME/rfd/dl_binder_design"
{
  echo "# captured $(date -u +%FT%TZ) on $(hostname)"
  echo "## dl_binder_design"
  if [ -d "$DL/.git" ]; then
    echo "remote:  $(git -C "$DL" config --get remote.origin.url)"
    echo "commit:  $(git -C "$DL" rev-parse HEAD)"
    echo "branch:  $(git -C "$DL" rev-parse --abbrev-ref HEAD)"
    echo "dirty files:"; git -C "$DL" status --porcelain
  else
    echo "NOT a git clone - no upstream commit recoverable from here"
  fi
  echo "## AF2 weights"
  for f in "$DL"/af2_initial_guess/model_weights/params/*.npz; do
    [ -e "$f" ] && echo "$(sha256sum "$f")"
  done
  echo "## container image"; echo "$IMAGE"; sha256sum "$IMAGE" 2>/dev/null | head -1
} > "$OUT/AF2_ENV_PROVENANCE.txt"

# the local modifications, as a real diff against the pinned commit
if [ -d "$DL/.git" ]; then
  git -C "$DL" diff > "$OUT/dl_binder_design_local.diff"
  echo "diff lines: $(wc -l < "$OUT/dl_binder_design_local.diff")"
fi

# the build recipe as it exists on the cluster
for f in "$HOME/rfd/install_af2.sh" "$HOME/rfd/pipc_af2.txt"; do
  [ -f "$f" ] && cp -v "$f" "$OUT/" || echo "MISSING $f"
done

# --- pip freeze needs the venv, which needs the container ---
INNER="$HOME/rfd/_capture_af2.sh"
cat > "$INNER" <<'EOS'
set -uo pipefail
source /workspace/rfd/venv_af2/bin/activate
python -c "import sys;print('python',sys.version)"
pip freeze
EOS
srun --container-image="$IMAGE" \
     --container-mounts="/home/$USER:/workspace" \
     --container-workdir=/workspace \
     bash /workspace/rfd/_capture_af2.sh > "$OUT/venv_af2_pip_freeze.txt" 2>"$OUT/venv_af2_pip_freeze.err"
echo "pip freeze lines: $(wc -l < "$OUT/venv_af2_pip_freeze.txt")"

echo "=== files captured ==="
ls -la "$OUT"
echo "=== provenance ==="
cat "$OUT/AF2_ENV_PROVENANCE.txt"
echo "=== done ==="
