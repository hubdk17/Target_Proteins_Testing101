#!/bin/bash
# Fold a sequence with REAL AlphaFold2 (localcolabfold) on a GPU COMPUTE NODE.
#
# THIS IS THE LOGIN-NODE FIX. AF2 inference is a heavy job and must run here,
# through Slurm on a compute node, NEVER on the login node (bcmnode1). The only
# step that needs the login node's internet is fetching the MSA, and that is a
# light query (see 65_check_net.sbatch and the note at the bottom), not a job.
#
# Usage (submit from ~/rfd so logs/ and relative paths resolve):
#   cd ~/rfd
#   sbatch scripts/64_colabfold_node.sbatch <input> <outdir>
#
# <input> is ONE of:
#   - a .a3m file, or a FOLDER of .a3m files  -> inference only, NEEDS NO INTERNET.
#     Use this for seq1/seq2 and anything whose MSA we already have cached.
#   - a .fasta  -> colabfold will try the MSA server api.colabfold.com; this only
#     works if the compute node has internet. Run 65_check_net.sbatch once to see.
#
# Mirrors the cluster's own GPU job docs (defq, --gres=gpu:1). No container is
# needed: localcolabfold's pixi env is self-contained (bundles its own JAX+CUDA).

#SBATCH --job-name=colabfold
#SBATCH --partition=defq
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --gres=gpu:1
#SBATCH --time=01:00:00
#SBATCH --exclude=dgxanode03
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err

set -euo pipefail
IN="${1:?usage: sbatch scripts/64_colabfold_node.sbatch <input.a3m|a3m_dir|input.fasta> <outdir>}"
OUT="${2:?usage: sbatch scripts/64_colabfold_node.sbatch <input> <outdir>}"
CF="$HOME/rfd/localcolabfold/.pixi/envs/default/bin/colabfold_batch"

mkdir -p logs "$OUT"
test -x "$CF" || { echo "colabfold_batch not found at $CF"; exit 1; }
test -e "$IN"  || { echo "input $IN missing"; exit 1; }

echo "node=$(hostname)  job=${SLURM_JOB_ID}  gpu=${CUDA_VISIBLE_DEVICES:-none}"
nvidia-smi -L || { echo "NO GPU VISIBLE - do not fall back to CPU, check the job"; exit 1; }
echo "input=$IN  outdir=$OUT  start=$(date)"

# AF2 inference on the GPU. 1 model, 3 recycles is our standard and is enough to
# match a crystal. Passing an .a3m / a3m dir makes colabfold skip the MSA server,
# so this run touches no network on the node.
"$CF" --num-models 1 --num-recycle 3 "$IN" "$OUT"

echo "=== done $(date) ==="
echo "ranked pdbs written: $(ls "$OUT"/*_unrelaxed_rank_001_*.pdb 2>/dev/null | wc -l)"
# Judge success by the output files + elapsed time, never by the Slurm state.
