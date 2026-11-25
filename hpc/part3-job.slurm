#!/bin/bash
#SBATCH --partition=cpuq
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --mem=16G
# Run one Part 3 R script in the image: PART3_SCRIPT, with PART3_ARGS, from the
# code directory. Array tasks pass their line through PART3_ARGS="... $ID".
set -euo pipefail
CODE="${SLURM_SUBMIT_DIR:-$PWD}"
cd "$CODE"
BASE=$(dirname "$CODE")
. hpc/part3-paths.sh
module load singularity > /dev/null 2>&1 || true
have_sha=$(sha256sum "$SIF" | cut -d' ' -f1)
[ "$have_sha" = "$SIF_SHA" ] || { echo "image $have_sha is not $SIF_SHA" >&2; exit 1; }
grep -qx "RemoteSha: $BAYESNEC_SHA" "$LIB/bayesnec/DESCRIPTION" ||
  { echo "$LIB does not hold bayesnec $BAYESNEC_SHA" >&2; exit 1; }
TAG="${SLURM_JOB_NAME:-job}-${SLURM_ARRAY_TASK_ID:-0}"
WORK="$BASE/tmp/$TAG"
rm -rf "$WORK"; mkdir -p "$WORK"
CACHE="${PART3_STAN_CACHE:-$CACHE_ROOT/$TAG}"
ARGS="${PART3_ARGS:-}"
ARGS="${ARGS//@ID@/${SLURM_ARRAY_TASK_ID:-}}"
RENV=(--env R_LIBS="$LIB" --env R_LIBS_USER="$LIB" --env R_LIBS_SITE=
      --env R_ENVIRON_USER=/dev/null --env R_PROFILE_USER=/dev/null
      --env TMPDIR="$WORK" --env XDG_CACHE_HOME="$WORK/xdg-cache"
      --env XDG_DATA_HOME="$WORK/xdg-data" --env PART2_STAN_CACHE="$CACHE"
      --env PART2_CORES="${SLURM_CPUS_PER_TASK:-1}" --env PART3_BASE="$BASE"
      --env PART3_SEED_ROOT="$CACHE_ROOT/seed")
echo "=== $(date -Is) $PART3_SCRIPT $ARGS on $(hostname)"
singularity exec -B "$DIVSENS":"$DIVSENS" --pwd "$CODE" "${RENV[@]}" "$SIF" \
  Rscript "$PART3_SCRIPT" $ARGS
rm -rf "$WORK"
echo "=== $(date -Is) done"
