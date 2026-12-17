#!/bin/bash
# Run the hinge check on a multi-domain target's gate-3 outputs. CPU only, seconds.
#   cd ~/rfd && sbatch scripts/78_hinge_check.sbatch
#   cd ~/rfd && SET=cea5a3b3 SPLIT=592 TARGET_LEN=177 sbatch scripts/78_hinge_check.sbatch

#SBATCH --job-name=hinge_check
#SBATCH --partition=defq
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=00:15:00
#SBATCH --exclude=dgxanode03
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err

set -uo pipefail
source "$HOME/rfd/venv_boltzgen/bin/activate"
cd "$HOME/rfd"
echo "node=$(hostname)  job=$SLURM_JOB_ID"
SET="${SET:-cea5a3b3}" SPLIT="${SPLIT:-592}" TARGET_LEN="${TARGET_LEN:-177}" \
DESIGNS="${DESIGNS:-}" python3 scripts/78_hinge_check.py
echo "=== done ==="
