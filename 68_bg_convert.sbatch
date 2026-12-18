#!/bin/bash
# Convert the MyBP-C C10 (seq2) BoltzGen designs into binder-first complex PDBs
# for gate-3. Runs on a COMPUTE NODE (this is processing, so not the login node).
# Thin wrapper over 47_bg_to_complex.py with the seq2/C10 target parameters.
# CPU only, seconds of work.
#
# Usage (checkout+pull first so the right 47 is in the tree):
#   cd ~/rfd/scripts && git checkout claude/project-thread-ho43or && git pull
#   # whole-surface baseline (defaults):
#   cd ~/rfd && sbatch scripts/68_bg_convert.sbatch
#   # myosin-site aimed designs:
#   cd ~/rfd && SET=mybpc_myo BG_GLOB='bg_mybpc_c10_myosite_*' sbatch scripts/68_bg_convert.sbatch
# Then paste me logs/bg_convert_<jobid>.out.

#SBATCH --job-name=bg_convert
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
# REPO: which clone of this repo to run helper scripts from. Each workstream should use
# its own clone (a sibling thread's checkout between submit and run can delete the file
# mid-job); default is the shared one so other threads are unaffected.
REPO="${REPO:-$HOME/rfd/scripts}"
source "$HOME/rfd/venv_boltzgen/bin/activate"
cd "$HOME/rfd"
echo "node=$(hostname)  job=$SLURM_JOB_ID"

# Target = the C10 receptor: seq2 starts PSFTQPLVNR, 94 aa, auth-numbered 1181-1274.
# SET/BG_GLOB overridable so the same script converts either the whole-surface
# (default) or the myosin-site-aimed design pool.
SET="${SET:-mybpc}" \
BG_GLOB="${BG_GLOB:-bg_mybpc_c10_bindany_*}" \
TARGET_PREFIX="${TARGET_PREFIX:-PSFTQPLVNR}" \
TARGET_LEN="${TARGET_LEN:-94}" \
TARGET_START="${TARGET_START:-1181}" \
  python3 "$REPO/47_bg_to_complex.py"

echo "=== done ==="
echo "complexes in cplx_in/${SET:-mybpc}:"
ls -la "$HOME/rfd/cplx_in/${SET:-mybpc}" 2>/dev/null | head -30
