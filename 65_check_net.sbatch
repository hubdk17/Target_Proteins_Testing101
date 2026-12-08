#!/bin/bash
# One-off: does a COMPUTE NODE have outbound internet? This decides how we fetch
# MSAs for brand-new sequences.
#   - If the colabfold MSA server returns an HTTP code (not UNREACHABLE), we can
#     fold a raw .fasta entirely on the node in one job -> nothing heavy ever
#     touches the login node.
#   - If it is UNREACHABLE, the MSA must be fetched on the login node (a light
#     network query = "minor extraction"), then inference runs on the node from
#     the cached .a3m via 64_colabfold_node.sbatch.
# No GPU requested on purpose - this is a 10-second network test.

#SBATCH --job-name=netcheck
#SBATCH --partition=defq
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --exclude=dgxanode03
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err

mkdir -p logs
echo "node=$(hostname)"
echo -n "colabfold MSA server (api.colabfold.com): "
curl -sS -m 20 -o /dev/null -w "HTTP %{http_code}\n" https://api.colabfold.com/ || echo "UNREACHABLE"
echo -n "github raw (raw.githubusercontent.com):   "
curl -sS -m 20 -o /dev/null -w "HTTP %{http_code}\n" https://raw.githubusercontent.com/ || echo "UNREACHABLE"
echo -n "pypi (pypi.org):                          "
curl -sS -m 20 -o /dev/null -w "HTTP %{http_code}\n" https://pypi.org/ || echo "UNREACHABLE"
