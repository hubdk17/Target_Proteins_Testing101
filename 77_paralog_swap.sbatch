#!/bin/bash
# Build the CEACAM1/5/6 paralog counter-screen inputs. CPU only, seconds. Read-only
# on the design; writes cplx_in/$SET and inputs/$SET.tsv.
#
#   cd ~/rfd && sbatch scripts/77_paralog_swap.sbatch
#   cd ~/rfd && SRC=$HOME/rfd/cplx_in/cea5n/cea5n_14.pdb SET=cea5n14_para sbatch scripts/77_paralog_swap.sbatch

#SBATCH --job-name=paralog_swap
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
SRC="${SRC:-$HOME/rfd/cplx_in/cea5n/cea5n_00.pdb}" SET="${SET:-cea5n_para}" \
  python3 "$REPO/77_paralog_swap.py"
echo "=== done ==="
