#!/bin/bash
#SBATCH --partition=cpuq
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=00:45:00
# Install bayesnec commit LIB_SHA from $DIVSENS_BASE/src/bayesnec-<tag> into
# $DIVSENS_BASE/lib-<tag>, inside image LIB_SIF. Submitted by hpc/lib-build.sh.
set -euo pipefail
DIVSENS="${DIVSENS_BASE:?}"
SHA="${LIB_SHA:?}"
SIF="${LIB_SIF:?}"
TAG=$(echo "$SHA" | cut -c1-8)
LIB="$DIVSENS/lib-$TAG"
module load singularity > /dev/null 2>&1 || true
have_sha=$(sha256sum "$SIF" | cut -d' ' -f1)
[ "$have_sha" = "${LIB_SIF_SHA:?}" ] || { echo "image $have_sha is not $LIB_SIF_SHA" >&2; exit 1; }

WORK="$DIVSENS/tmp/lib-$TAG-${SLURM_JOB_ID:-0}"
[ -d "$LIB" ] && chmod -R u+w "$LIB"
rm -rf "$WORK" "$LIB"
mkdir -p "$WORK" "$LIB"
# From a copy, because R CMD INSTALL may write into the source tree.
cp -r "$DIVSENS/src/bayesnec-$TAG" "$WORK/bayesnec"
EXEC=(singularity exec -B "$DIVSENS":"$DIVSENS" --pwd "$WORK"
      --env R_LIBS="$LIB" --env R_LIBS_USER="$LIB" --env R_LIBS_SITE=
      --env R_ENVIRON_USER=/dev/null --env R_PROFILE_USER=/dev/null
      --env TMPDIR="$WORK" "$SIF")
"${EXEC[@]}" R CMD INSTALL --library="$LIB" "$WORK/bayesnec"
"${EXEC[@]}" Rscript -e "
  p <- find.package('bayesnec')
  if (!identical(normalizePath(dirname(p)), normalizePath('$LIB')))
    stop('bayesnec resolved to ', p)
  d <- utils::packageDescription('bayesnec')
  if (!identical(d\$RemoteSha, '$SHA')) stop('installed commit ', d\$RemoteSha)
  cat('bayesnec', d\$Version, d\$RemoteSha, 'in', p, '\n')
  cat('brms', as.character(packageVersion('brms')), 'loo',
      as.character(packageVersion('loo')), 'cmdstan',
      as.character(cmdstanr::cmdstan_version()), '\n')"
chmod -R a-w "$LIB"
rm -rf "$WORK"
