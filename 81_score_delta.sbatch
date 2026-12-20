#!/bin/bash
# Compare two gate-3 score files design by design (AF2 is not reproducible, so a repeat run
# measures the noise floor ON THIS TARGET rather than on IL-6 where we first measured it).
# CPU only, instant.
#
#   cd ~/rfd && REPO=$HOME/rfd/scripts_onco A=cp_cea5a3_cea5a3_1218_1944.sc \
#     B=cp_cea5a3_cea5a3_1220_1500.sc sbatch scripts_onco/81_score_delta.sbatch
# Paths are taken relative to ~/rfd unless absolute.

#SBATCH --job-name=score_delta
#SBATCH --partition=defq
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --exclude=dgxanode03
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err

set -uo pipefail
REPO="${REPO:-$HOME/rfd/scripts}"
cd "$HOME/rfd"
A="${A:?set A=<first .sc>}"
B="${B:?set B=<second .sc>}"
echo "node=$(hostname) job=$SLURM_JOB_ID"
echo "A=$A"; echo "B=$B"
head -1 "$A"; head -1 "$B"
awk -f "$REPO/81_score_delta.awk" "$A" "$B"
echo "=== done ==="
