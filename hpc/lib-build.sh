#!/bin/bash
# Install one bayesnec commit into a library of its own on the AIMS HPC.
#
#   hpc/lib-build.sh <commit>          # stage the commit, submit the install; prints the job id
#   hpc/lib-build.sh <commit> --check  # the commit and version installed in that library
#
# The library is $DIVSENS/lib-<first eight characters of the commit>, built inside
# the image of hpc/part3-paths.sh, so that it is the image every Part 3 task runs.
# hpc/part3-paths.sh names the library the tasks load. The commit is read from the
# local checkout BAYESNEC_SRC (hpc/local.conf), because it need not be on GitHub.
set -euo pipefail
# shellcheck source=hpc/common.sh
. "$(dirname "${BASH_SOURCE[0]}")/common.sh"
: "${BAYESNEC_SRC:?set BAYESNEC_SRC in hpc/local.conf}"
commit="${1:?commit}"
full=$(git -C "$BAYESNEC_SRC" rev-parse --verify "${commit}^{commit}")
tag=$(echo "$full" | cut -c1-8)
lib="$BASE/lib-$tag"
src="$BASE/src/bayesnec-$tag"
# shellcheck source=hpc/part3-paths.sh
image=$(BASE="$BASE/part3"; . hpc/part3-paths.sh; echo "$SIF $SIF_SHA")

if [ "${2:-}" = --check ]; then
  remote "grep -E '^(Version|RemoteSha):' $lib/bayesnec/DESCRIPTION"
  exit 0
fi

stage=$(mktemp -d); trap 'rm -rf "$stage"' EXIT
git -C "$BAYESNEC_SRC" archive --prefix=bayesnec/ "$full" | tar -x -C "$stage"
# The tasks record RemoteSha with every output, and the collate scripts check it.
printf 'RemoteType: local\nRemoteSha: %s\n' "$full" >> "$stage/bayesnec/DESCRIPTION"
remote "mkdir -p $BASE/src $BASE/logs"
rsync -az --delete -e "$RSYNC_SSH" "$stage/bayesnec/" "$HOST:$src/"
rsync -az -e "$RSYNC_SSH" hpc/lib-build.slurm "$HOST:$BASE/src/lib-build.slurm"
remote "cd $BASE && sbatch --parsable --partition=$PARTITION --job-name=lib-$tag --output=$BASE/logs/%x-%j.log --export=ALL,DIVSENS_BASE=$BASE,LIB_SHA=$full,LIB_SIF='${image% *}',LIB_SIF_SHA=${image#* } src/lib-build.slurm"
