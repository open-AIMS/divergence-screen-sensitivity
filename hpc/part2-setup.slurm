#!/bin/bash
#SBATCH --partition=cpuq
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=00:45:00
# Install the pinned bayesnec into the Part 2 library, inside the image. Tasks
# load it read-only. Submitted by hpc/part2-hpc.sh setup from the code directory.
set -euo pipefail

CODE="${SLURM_SUBMIT_DIR:-$PWD}"
cd "$CODE"
BASE=$(dirname "$CODE")
. hpc/part2-paths.sh
module load singularity > /dev/null 2>&1 || true
have_sha=$(sha256sum "$SIF" | cut -d' ' -f1)
[ "$have_sha" = "$SIF_SHA" ] || { echo "image $have_sha is not $SIF_SHA" >&2; exit 1; }

WORK="$BASE/tmp/setup"
[ -d "$LIB" ] && chmod -R u+w "$LIB"
rm -rf "$WORK" "$LIB"
mkdir -p "$WORK" "$LIB"
# From a copy, because R CMD INSTALL may write into the source tree.
cp -r "$BASE/bayesnec-src" "$WORK/bayesnec"
EXEC=(singularity exec -B "$DIVSENS":"$DIVSENS" --pwd "$CODE"
      --env R_LIBS="$LIB" --env R_LIBS_USER="$LIB" --env R_LIBS_SITE=
      --env R_ENVIRON_USER=/dev/null --env R_PROFILE_USER=/dev/null
      --env TMPDIR="$WORK" "$SIF")
"${EXEC[@]}" R CMD INSTALL --library="$LIB" "$WORK/bayesnec"
"${EXEC[@]}" Rscript -e "
  p <- find.package('bayesnec')
  if (!identical(normalizePath(dirname(p)), normalizePath('$LIB')))
    stop('bayesnec resolved to ', p)
  d <- utils::packageDescription('bayesnec')
  if (!startsWith(d\$RemoteSha, '$BAYESNEC_SHA')) stop('installed commit ', d\$RemoteSha)
  cat('bayesnec', d\$Version, d\$RemoteSha, 'in', p, '\n')
  cat('brms', as.character(packageVersion('brms')), 'cmdstan',
      as.character(cmdstanr::cmdstan_version()), '\n')"
chmod -R a-w "$LIB"
rm -rf "$WORK"
