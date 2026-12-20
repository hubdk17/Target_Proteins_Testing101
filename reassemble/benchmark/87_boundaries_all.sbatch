#!/bin/bash
# Boundary call on every benchmark protein, each with its own offset.
# CPU, seconds of work, but it still goes through Slurm.
#
#   cd ~/rfd
#   sbatch --job-name=bmbound scripts/reassemble/benchmark/87_boundaries_all.sbatch
#   cat $(ls -t ~/rfd/logs/bmbound_*.out | head -1)
#
# Offsets come from 86_build_benchmark.py, which derives them by matching
# modelled residues against SEQRES rather than reading a header.

#SBATCH --job-name=bmbound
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
PY=$(command -v python3 || true)
if [ -z "$PY" ]; then PY="$HOME/rfd/localcolabfold/.pixi/envs/default/bin/python3"; fi
test -x "$PY" || { echo "no python3 found on $(hostname)"; exit 1; }
echo "node=$(hostname)  job=${SLURM_JOB_ID}  start=$(date)"

OUT="${OUT:-reassembly/benchmark}"
mkdir -p "$OUT"
missing=0

run_one () {           # name  run_dir  offset
  local name="$1" dir="$2" off="$3"
  echo
  echo "##################### $name (offset $off)"
  local js
  js=$(ls "$dir"/*scores_rank_001*.json 2>/dev/null | head -1)
  if [ -z "$js" ]; then
    echo "MISSING: no scores json in $dir - did the fold finish?"
    missing=$((missing + 1))
    return
  fi
  "$PY" -I scripts/reassemble/80_boundaries.py "$js" --offset "$off" \
    | tee "$OUT/${name}_boundaries.txt"
}

run_one adk        af_runs/bm_adk          0
run_one calmodulin af_runs/bm_calmodulin   0
run_one albumin    af_runs/bm_albumin      0
run_one klenow     af_runs/bm_klenow     323
run_one abl        af_runs/bm_abl         42
run_one csrc       af_runs/csrc_full      81

echo
echo "===== done $(date); $missing protein(s) had no fold output ====="
