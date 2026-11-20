#!/bin/bash
# Prepare the cluster for this compendium, once:
#   hpc/setup-hpc.sh            # copy the image, stage bayesnec, submit the install job
#   hpc/setup-hpc.sh --check    # report what is in place
# The install job puts the pinned bayesnec into $BASE/lib-<sha>, which the
# Part 1 and Part 2 tasks load read-only. See hpc/README.md.
set -euo pipefail
# shellcheck source=hpc/common.sh
. "$(dirname "${BASH_SOURCE[0]}")/common.sh"
: "${SIF_SOURCE:?set SIF_SOURCE in hpc/local.conf}"
: "${SIF_SHA256:?set SIF_SHA256 in hpc/local.conf}"
: "${BAYESNEC_SRC:?set BAYESNEC_SRC in hpc/local.conf}"

if [ "${1:-}" = --check ]; then
  remote "sha256sum $BASE/image/divsens.sif 2>/dev/null; ls $LIB 2>/dev/null; cat $LIB/SHA 2>/dev/null" || true
  exit 0
fi

deploy_code() {
  remote "mkdir -p $BASE/code $BASE/src $BASE/image $BASE/logs"
  rsync -az --delete -e "$RSYNC_SSH" --exclude local.conf ./R ./hpc ./DESCRIPTION "$HOST:$BASE/code/"
}
deploy_code

have=$(remote "sha256sum $BASE/image/divsens.sif 2>/dev/null | cut -d' ' -f1")
if [ "$have" != "$SIF_SHA256" ]; then
  echo "==> copying the image on the cluster"
  remote "cp $SIF_SOURCE $BASE/image/divsens.sif.part && mv $BASE/image/divsens.sif.part $BASE/image/divsens.sif"
  have=$(remote "sha256sum $BASE/image/divsens.sif | cut -d' ' -f1")
  [ "$have" = "$SIF_SHA256" ] || { echo "image digest $have does not match SIF_SHA256" >&2; exit 1; }
fi

full=$(git -C "$BAYESNEC_SRC" rev-parse --verify "${BAYESNEC_SHA}^{commit}")
stage=$(mktemp -d); trap 'rm -rf "$stage"' EXIT
git -C "$BAYESNEC_SRC" archive --prefix=bayesnec/ "$full" | gzip > "$stage/bayesnec-$BAYESNEC_SHA.tar.gz"
echo "$full" > "$stage/bayesnec-$BAYESNEC_SHA.sha"
rsync -az -e "$RSYNC_SSH" "$stage/" "$HOST:$BASE/src/"

job=$(remote "cd $BASE && sbatch --parsable --partition=$PARTITION --export=ALL,DIVSENS_BASE=$BASE,DIVSENS_SHA=$BAYESNEC_SHA code/hpc/setup.sbatch")
echo "submitted the bayesnec install as job $job"
echo "$job"
