#!/bin/bash
#SBATCH --partition=cpuq
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
# Estimates and rule averages of one line of a Part 2 task file, from the
# stored fits. Submitted by hpc/part2-hpc.sh average from the code directory,
# with PART2_TASKS and PART2_OUT as for hpc/part2-task.slurm. Nothing is
# compiled, so no Stan cache is needed.
set -euo pipefail

CODE="${SLURM_SUBMIT_DIR:-$PWD}"
cd "$CODE"
BASE=$(dirname "$CODE")
. hpc/part2-paths.sh
TASKS="hpc/part2-tasks/$PART2_TASKS"
[ -f "$TASKS" ] || { echo "no task file $TASKS" >&2; exit 1; }
LINES="${SLURM_ARRAY_TASK_ID:?an array task}"

module load singularity > /dev/null 2>&1 || true
have_sha=$(sha256sum "$SIF" | cut -d' ' -f1)
[ "$have_sha" = "$SIF_SHA" ] || { echo "image $have_sha is not $SIF_SHA" >&2; exit 1; }

TAG="avg-${PART2_TASKS%.txt}-$LINES"
WORK="$BASE/tmp/$TAG"
OUT="$BASE/$PART2_OUT"
rm -rf "$WORK"
mkdir -p "$WORK"
RENV=(--env R_LIBS="$LIB" --env R_LIBS_USER="$LIB" --env R_LIBS_SITE=
      --env R_ENVIRON_USER=/dev/null --env R_PROFILE_USER=/dev/null
      --env TMPDIR="$WORK" --env XDG_CACHE_HOME="$WORK/xdg-cache"
      --env XDG_DATA_HOME="$WORK/xdg-data"
      --env PART2_ROOT="$OUT" --env PART2_CORES="${SLURM_CPUS_PER_TASK:-4}")
echo "=== $(date -Is) average $PART2_TASKS line $LINES on $(hostname)"
singularity exec -B "$DIVSENS":"$DIVSENS" --pwd "$CODE" "${RENV[@]}" "$SIF" \
  Rscript hpc/part2-average.R "$TASKS" $LINES
rm -rf "$WORK"
echo "=== $(date -Is) done"
