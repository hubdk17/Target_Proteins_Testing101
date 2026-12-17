#!/bin/bash
# Run the domain-reassembly layer: boundary call + assembly + scorecard.
# CPU only, no GPU, seconds of work - but it still goes through Slurm, because
# nothing runs on the login node.
#
# Usage (submit from ~/rfd):
#   cd ~/rfd
#   CFG=scripts/reassemble/p53_assembly.json \
#   SCORES=scripts/results/af_p53_full/p53_full_1-393_scores_rank_001_alphafold2_ptm_model_1_seed_000.json \
#   OUT=reassembly/p53 sbatch --job-name=p53asm scripts/reassemble/82_reassemble.sbatch
#
# SCORES is optional; given, the boundary call runs first so the cores and
# linkers in the config can be checked against what the fold actually supports.
# REF is optional; given, each model is compared to a known arrangement, e.g.
#   REF=scripts/reassemble/reference/3kmd_dbd_tetramer.pdb
# REACH=1 runs the reachability docking (a couple of minutes on one core).
# STEER=1 runs the steering experiment (about a minute).
# N_MODELS / SEED / MAX_TRIES override the config without editing it.
# STRIDE thins the residues used by the comparison (4 is safe, and much faster).

#SBATCH --job-name=reassemble
#SBATCH --partition=defq
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=00:40:00
#SBATCH --exclude=dgxanode03
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err

set -euo pipefail
CFG="${CFG:?set CFG=<assembly config json>}"
OUT="${OUT:-reassembly/out}"
SCORES="${SCORES:-}"

mkdir -p logs "$OUT"
PY=$(command -v python3 || true)
if [ -z "$PY" ]; then PY="$HOME/rfd/localcolabfold/.pixi/envs/default/bin/python3"; fi
test -x "$PY" || { echo "no python3 found on $(hostname)"; exit 1; }

echo "node=$(hostname)  job=${SLURM_JOB_ID}  python=$PY"
echo "config=$CFG  outdir=$OUT  start=$(date)"
echo

if [ -n "$SCORES" ]; then
  echo "===== boundary call ====="
  "$PY" -I scripts/reassemble/80_boundaries.py "$SCORES" | tee "$OUT/boundaries.txt"
  echo
fi

echo "===== assembly ====="
"$PY" -I scripts/reassemble/81_assemble.py "$CFG" "$OUT"

if [ -n "${REF:-}" ]; then
  echo
  echo "===== arrangement vs a known reference ====="
  "$PY" -I scripts/reassemble/83_compare_arrangement.py --stride "${STRIDE:-1}" "$REF" "$OUT"/*.pdb \
    | tee "$OUT/arrangement_vs_reference.txt"
fi

if [ -n "${REACH:-}" ]; then
  echo
  echo "===== reachability of the reference arrangement ====="
  "$PY" -I scripts/reassemble/84_reachability.py "$CFG" "$OUT" \
    | tee "$OUT/reachability.txt"
fi

if [ -n "${STEER:-}" ]; then
  echo
  echo "===== steering: how much do weak restraints determine? ====="
  "$PY" -I scripts/reassemble/85_steer.py "$CFG" "$OUT" | tee "$OUT/steering.txt"
fi

echo
echo "===== junction scorecard ====="
cat "$OUT/junction_scorecard.tsv"
echo
echo "===== ensemble summary ====="
cat "$OUT/ensemble_summary.tsv"
echo "=== done $(date) ==="
# Success is the model files plus this scorecard, never the Slurm state.
echo "models in $OUT: $(ls "$OUT"/*.pdb 2>/dev/null | wc -l)"
