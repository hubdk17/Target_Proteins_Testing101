#!/bin/bash
# Identify a model's fold: structure-search a PDB against PDB100 + AFDB50 on the
# Foldseek web server. Runs on a COMPUTE NODE (nodes have internet); no GPU.
# search.foldseek.com is blocked from the cloud container, so this is how we ID folds.
#
# Usage (from ~/rfd):
#   cd ~/rfd && sbatch scripts/66_foldseek.sbatch <model.pdb> <outdir>
# Then paste me the job log (logs/foldseek_<jobid>.out) - the top hits are printed there.

#SBATCH --job-name=foldseek
#SBATCH --partition=defq
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:15:00
#SBATCH --exclude=dgxanode03
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err

set -euo pipefail
PDB="${1:?usage: sbatch scripts/66_foldseek.sbatch <model.pdb> <outdir>}"
OUT="${2:?usage: sbatch scripts/66_foldseek.sbatch <model.pdb> <outdir>}"
API=https://search.foldseek.com/api
mkdir -p logs "$OUT"
test -f "$PDB" || { echo "input $PDB missing"; exit 1; }

echo "node=$(hostname)  submitting $PDB to Foldseek ..."
# pdb100 + cath50 are experimental/classified (real crystals); afdb50 is predicted.
ID=$(curl -sS -X POST -F q=@"$PDB" -F mode=3diaa \
       -F 'database[]=pdb100' -F 'database[]=cath50' -F 'database[]=afdb50' "$API/ticket" \
     | sed -E 's/.*"id":"([^"]+)".*/\1/')
echo "ticket=$ID"
test -n "$ID" || { echo "no ticket id returned - check the POST response"; exit 1; }

for i in $(seq 1 90); do
  ST=$(curl -sS "$API/ticket/$ID" | sed -E 's/.*"status":"([^"]+)".*/\1/')
  echo "poll $i: $ST"
  [ "$ST" = "COMPLETE" ] && break
  [ "$ST" = "ERROR" ] && { echo "Foldseek reported ERROR"; exit 1; }
  sleep 5
done

curl -sS -o "$OUT/fs.tar.gz" "$API/result/download/$ID"
tar -xzf "$OUT/fs.tar.gz" -C "$OUT"

echo "===== RESULT FILES (per-database hit counts) ====="
ls -la "$OUT"
for m8 in "$OUT"/*.m8; do
  [ -e "$m8" ] || continue
  echo "--- ${m8##*/}  ($(wc -l < "$m8") hits) ---"
  # trim the long alignment field so lines stay readable; keeps target + description + scores
  [ -s "$m8" ] && cut -c1-200 "$m8" | head -8
done
echo "===== done $(date) ====="
