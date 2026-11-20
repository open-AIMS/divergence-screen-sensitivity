#!/bin/bash
#SBATCH --partition=cpuq
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --output=logs/%x-%A_%a.log
# One Part 2 task: one line of a task file, or every line where the job is not
# an array (the pilot). Submitted by hpc/part2-hpc.sh from the code directory,
# with PART2_TASKS (task file name) and PART2_OUT (output directory name).
# --cpus-per-task=4: one fit samples its four chains in parallel.
set -euo pipefail

CODE="${SLURM_SUBMIT_DIR:-$PWD}"
cd "$CODE"
BASE=$(dirname "$CODE")
. hpc/part2-paths.sh
TASKS="hpc/part2-tasks/$PART2_TASKS"
[ -f "$TASKS" ] || { echo "no task file $TASKS" >&2; exit 1; }
if [ -n "${SLURM_ARRAY_TASK_ID:-}" ]; then
  LINES="$SLURM_ARRAY_TASK_ID"
else
  LINES=$(seq 1 "$(grep -c . "$TASKS")" | tr '\n' ' ')
fi

module load singularity > /dev/null 2>&1 || true
command -v singularity > /dev/null || { echo "singularity not on PATH" >&2; exit 1; }
have_sha=$(sha256sum "$SIF" | cut -d' ' -f1)
[ "$have_sha" = "$SIF_SHA" ] || { echo "image $have_sha is not $SIF_SHA" >&2; exit 1; }
[ -f "$LIB/bayesnec/DESCRIPTION" ] || { echo "bayesnec is not installed in $LIB" >&2; exit 1; }

# A cache of compiled programs per task, because cmdstanr does not lock its
# cache. It starts as hard links to the programs the pilot compiled; cmdstanr
# replaces a program by deleting and copying, so a recompile cannot alter them.
TAG="${PART2_TASKS%.txt}-${SLURM_ARRAY_TASK_ID:-all}"
if [ "$PART2_OUT" = pilot ]; then
  CACHE="$CACHE_ROOT/seed"
else
  CACHE="$CACHE_ROOT/$TAG"
  mkdir -p "$CACHE"
  for l in $LINES; do
    sc=$(sed -n "${l}p" "$TASKS" | awk '{print $2}')
    if [ -d "$CACHE_ROOT/seed/$sc" ] && [ ! -d "$CACHE/$sc" ]; then
      cp -al "$CACHE_ROOT/seed/$sc" "$CACHE/$sc" 2> /dev/null || cp -rp "$CACHE_ROOT/seed/$sc" "$CACHE/$sc"
    fi
  done
fi
WORK="$BASE/tmp/$TAG"
OUT="$BASE/$PART2_OUT"
rm -rf "$WORK"
mkdir -p "$WORK" "$CACHE" "$OUT"

# The account's own library and startup files must not reach R in the image.
RENV=(--env R_LIBS="$LIB" --env R_LIBS_USER="$LIB" --env R_LIBS_SITE=
      --env R_ENVIRON_USER=/dev/null --env R_PROFILE_USER=/dev/null
      --env TMPDIR="$WORK" --env XDG_CACHE_HOME="$WORK/xdg-cache"
      --env XDG_DATA_HOME="$WORK/xdg-data"
      --env PART2_ROOT="$OUT" --env PART2_STAN_CACHE="$CACHE"
      --env PART2_CORES="${SLURM_CPUS_PER_TASK:-4}")
echo "=== $(date -Is) $PART2_TASKS lines $LINES on $(hostname)"
singularity exec -B "$DIVSENS":"$DIVSENS" --pwd "$CODE" "${RENV[@]}" "$SIF" \
  Rscript hpc/part2-run.R "$TASKS" $LINES
rm -rf "$WORK"
echo "=== $(date -Is) done"
