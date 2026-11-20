#!/bin/bash
#SBATCH --job-name=divsens-setup
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:30:00
#SBATCH --output=logs/setup-%j.log
# Install the pinned bayesnec into $DIVSENS_BASE/lib-<sha>, inside the image.
# Submitted by hpc/setup-hpc.sh from $DIVSENS_BASE.
set -euo pipefail
BASE="${DIVSENS_BASE:?}"
SHA="${DIVSENS_SHA:?}"
cd "$BASE"
module load singularity || true
SIF="$BASE/image/divsens.sif"
LIB="$BASE/lib-$SHA"
WORK="$BASE/tmp/setup-${SLURM_JOB_ID:-0}"
[ -d "$LIB" ] && chmod -R u+w "$LIB"
rm -rf "$LIB" "$WORK"; mkdir -p "$LIB" "$WORK"
tar -xzf "src/bayesnec-$SHA.tar.gz" -C "$WORK"
# The image binds the home directory, so the account's own library and startup
# files would otherwise reach R inside it.
RENV=(--env R_LIBS="$LIB" --env R_LIBS_USER="$LIB" --env R_LIBS_SITE=
      --env R_ENVIRON_USER=/dev/null --env R_PROFILE_USER=/dev/null
      --env TMPDIR="$WORK")
EXEC=(singularity exec -B "$BASE":"$BASE" --pwd "$BASE" "${RENV[@]}" "$SIF")
"${EXEC[@]}" R CMD INSTALL --library="$LIB" "$WORK/bayesnec"
"${EXEC[@]}" Rscript -e '
  p <- find.package("bayesnec")
  if (!identical(normalizePath(dirname(p)), normalizePath(Sys.getenv("R_LIBS"))))
    stop("bayesnec resolved to ", p, ", not the task library")
  cat("bayesnec", as.character(packageVersion("bayesnec")), "from", p, "\n")'
cp "src/bayesnec-$SHA.sha" "$LIB/SHA"
chmod -R a-w "$LIB"
rm -rf "$WORK"
echo "installed bayesnec $(cat "$LIB/SHA") into $LIB"
