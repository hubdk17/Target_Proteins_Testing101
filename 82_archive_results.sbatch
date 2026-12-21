#!/bin/bash
# Archive every result of the OncoFlow binder workstream INTO THE REPO, so the work is
# readable with no cluster access at all.
#
#   cd ~/rfd && REPO=$HOME/rfd/scripts_onco sbatch scripts_onco/82_archive_results.sbatch
#
# Copies, per design set: the gate-3 score files (plain text, these are the measurements),
# the designed poses, the AF2 predicted complexes, and the BoltzGen designed cifs.
# Structures go in one .tar.gz per set so the repo stays navigable; the score files stay
# plain so they can be read on GitHub directly.
# Runs ENTIRELY on a compute node, including the git commit. Only `git push` is left for
# the login node, which needs the token prompt.
#
# Env: SETS="cea5n cea5n_ctrl ..." to override the default list. ONLY_SCORES=1 for a quick
# first pass with no structures.

#SBATCH --job-name=archive_onco
#SBATCH --partition=defq
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH --exclude=dgxanode03
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err

set -uo pipefail
REPO="${REPO:-$HOME/rfd/scripts_onco}"
BRANCH="${BRANCH:-claude/project-thread-ltdv5c}"
RFD="$HOME/rfd"
OUT="$REPO/results/oncoflow"
SETS="${SETS:-cea5n cea5n_ctrl cea5n_para cea5n_para2 cea5a3b3 cea5a3 egfrd3 cea6n}"
ONLY_SCORES="${ONLY_SCORES:-0}"

echo "node=$(hostname) job=${SLURM_JOB_ID:-none}"
cd "$REPO" || { echo "FATAL: no repo at $REPO"; exit 1; }
git checkout "$BRANCH" || { echo "FATAL: cannot checkout $BRANCH"; exit 1; }
git pull --no-edit || echo "WARN: pull failed, continuing with the local tree"
mkdir -p "$OUT/scores"

copied=0

# --- 1. score files: every gate-3 run this workstream has produced -----------------
echo "=== score files ==="
for f in "$RFD"/cp_cea5*.sc "$RFD"/cp_egfrd3*.sc "$RFD"/cp_cea6n*.sc; do
  [ -e "$f" ] || continue
  cp -p "$f" "$OUT/scores/" && { echo "  $(basename "$f")"; copied=$((copied+1)); }
done

# --- 2. structures, one tarball per set -------------------------------------------
if [ "$ONLY_SCORES" != "1" ]; then
  for s in $SETS; do
    for kind in cplx_in cplx_out; do
      d="$RFD/$kind/$s"
      [ -d "$d" ] || continue
      case "$kind" in
        cplx_in)  name="designed_poses" ;;
        cplx_out) name="af2_predictions" ;;
      esac
      mkdir -p "$OUT/$s"
      tgz="$OUT/$s/${name}.tar.gz"
      tar czf "$tgz" -C "$RFD/$kind" "$s" 2>/dev/null
      n=$(ls -1 "$d" | wc -l)
      sz=$(du -h "$tgz" | cut -f1)
      echo "  $s/$name.tar.gz  ($n files, $sz)"
      copied=$((copied+1))
    done
  done

  # --- 3. BoltzGen designed structures (the generator's own output) ----------------
  echo "=== boltzgen design pools ==="
  mkdir -p "$OUT/boltzgen"
  for d in "$RFD"/outputs/bg_ceacam5_* "$RFD"/outputs/bg_egfr_* "$RFD"/outputs/bg_ceacam6_*; do
    [ -d "$d" ] || continue
    b=$(basename "$d")
    sub="$d/intermediate_designs_inverse_folded"
    [ -d "$sub" ] || { echo "  SKIP $b (no inverse-folded dir)"; continue; }
    tar czf "$OUT/boltzgen/${b}.tar.gz" -C "$d" intermediate_designs_inverse_folded 2>/dev/null
    echo "  ${b}.tar.gz  ($(ls -1 "$sub" | wc -l) files, $(du -h "$OUT/boltzgen/${b}.tar.gz" | cut -f1))"
    copied=$((copied+1))
  done
fi

# --- 4. refuse to commit an empty archive, and flag anything GitHub will reject ----
echo "=== size check (GitHub rejects a single file over 100 MB) ==="
find "$OUT" -type f -size +90M -printf '  TOO BIG: %p (%s bytes)\n' || true
echo "total archive size: $(du -sh "$OUT" | cut -f1)"
if [ "$copied" -eq 0 ]; then
  echo "FATAL: copied nothing - refusing to commit"
  exit 1
fi

# --- 5. manifest ------------------------------------------------------------------
{
  echo "# OncoFlow binder workstream - archived results"
  echo
  echo "Archived $(date -u '+%Y-%m-%d %H:%M UTC') from $(hostname):$RFD by 82_archive_results.sbatch."
  echo
  echo "## Contents"
  echo '- `scores/` - gate-3 score files, plain text. `pae_interaction` is the gate (< ~10 passes).'
  echo '- `<set>/designed_poses.tar.gz` - the complexes as DESIGNED (BoltzGen pose), input to the gate.'
  echo '- `<set>/af2_predictions.tar.gz` - the AF2 initial-guess predicted complexes (`*_af2pred.pdb`).'
  echo '- `boltzgen/` - the generator'"'"'s own inverse-folded designs (.cif).'
  echo
  echo "## Sets"
  echo '| set | target | designs in | designs out |'
  echo '|---|---|---|---|'
  for s in $SETS; do
    i="-"; o="-"
    [ -d "$RFD/cplx_in/$s" ]  && i=$(ls -1 "$RFD/cplx_in/$s"  | wc -l)
    [ -d "$RFD/cplx_out/$s" ] && o=$(ls -1 "$RFD/cplx_out/$s" | wc -l)
    [ "$i" = "-" ] && [ "$o" = "-" ] && continue
    echo "| $s | see oncoflow/*_receptor.pdb | $i | $o |"
  done
  echo
  echo "## Files"
  cd "$OUT" && find . -type f -printf '%p\t%s bytes\n' | sort
} > "$OUT/MANIFEST.md"
echo "=== manifest ==="
cat "$OUT/MANIFEST.md"

# --- 6. commit on the node (policy: nothing but git push runs on the login node) ----
cd "$REPO"
git add results/oncoflow
git -c user.name="$(git config user.name || echo hubdk17)" \
    -c user.email="$(git config user.email || echo hubdk17@users.noreply.github.com)" \
    commit -m "Archive OncoFlow binder results: score files, designed poses, AF2 predictions" \
  || echo "nothing new to commit"
git log --oneline -1
echo "=== done - now run on the login node:  cd ~/rfd/scripts_onco && git -c credential.helper= push origin $BRANCH ==="
