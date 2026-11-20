#!/bin/bash
# Part 2 on the AIMS HPC: deploy, install bayesnec, submit, check and fetch.
#
#   hpc/part2-hpc.sh deploy                       # code, design, task files, bayesnec source, image
#   hpc/part2-hpc.sh setup [after]                # install bayesnec; prints the job id
#   hpc/part2-hpc.sh pilot <time> [after]         # the pilot, one task; prints the job id
#   hpc/part2-hpc.sh array <name> <time> [dep]    # name: armA, armB or armBrefit; prints the job id
#   hpc/part2-hpc.sh average <name> <time> [dep]  # name: armA or armB; estimates and rule averages
#   hpc/part2-hpc.sh status                       # queue and finished replicates
#   hpc/part2-hpc.sh fetch                        # summaries into ignore/part2/
#
# [after] is a job id the job waits for (afterok). [dep] is a full SLURM
# dependency such as aftercorr:<id>. Settings are in hpc/local.conf (git-ignored):
# HOST, the login node as ssh takes it; PART2_IMAGE_FROM, a path on the cluster
# holding the reanalysis image, copied once; BAYESNEC_SRC, the local checkout
# holding commit bd160b83 (default ../bayesnec-release-3.0.0). PART2_SBATCH_ARGS
# adds sbatch options to pilot and array, e.g. --nice=50. PART2_ARRAY replaces the
# array's index list, e.g. PART2_ARRAY=3,17 to resubmit two tasks; a task skips every
# replicate whose summary already exists.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")/.."

# shellcheck source=/dev/null
[ -f hpc/local.conf ] && . ./hpc/local.conf
: "${HOST:?set HOST in hpc/local.conf}"
BAYESNEC_SRC="${BAYESNEC_SRC:-../bayesnec-release-3.0.0}"
MAX_TASKS="${MAX_TASKS:-8}"
SSH_ARGS=(-o BatchMode=yes -o UpdateHostKeys=no -o LogLevel=ERROR)
RSYNC_SSH="ssh -o BatchMode=yes -o UpdateHostKeys=no -o LogLevel=ERROR"
remote() { ssh -n "${SSH_ARGS[@]}" "$HOST" "module load slurm >/dev/null 2>&1 || true; $*"; }

RUSER=$(remote 'echo $USER')
BASE="/export/scratch/$RUSER/divsens/part2"
CODE="$BASE/code"
# shellcheck source=hpc/part2-paths.sh
. hpc/part2-paths.sh

out_of() { case "$1" in armA) echo armA ;; armB|armBrefit) echo armB ;; pilot) echo pilot ;; esac; }

cmd="${1:-}"; shift || true
case "$cmd" in
  deploy)
    full=$(git -C "$BAYESNEC_SRC" rev-parse --verify "${BAYESNEC_SHA}^{commit}")
    stage=$(mktemp -d); trap 'rm -rf "$stage"' EXIT
    git -C "$BAYESNEC_SRC" archive --prefix=bayesnec/ "$full" | tar -x -C "$stage"
    printf 'RemoteType: local\nRemoteSha: %s\n' "$full" >> "$stage/bayesnec/DESCRIPTION"
    dirty=$(git status --porcelain -- R hpc data/part2 | wc -l)
    {
      echo "deploy: $(date -Is)"
      echo "compendium_commit: $(git rev-parse HEAD) (${dirty} changed or new file(s) under R/, hpc/ and data/part2/)"
      echo "bayesnec_commit: $full"
      echo "image: $SIF_SHA"
    } > "$stage/PROVENANCE"
    remote "mkdir -p $CODE/data/part2 $BASE/logs $BASE/image"
    rsync -az --delete -e "$RSYNC_SSH" --exclude local.conf R hpc DESCRIPTION "$HOST:$CODE/"
    rsync -az -e "$RSYNC_SSH" data/part2/design.rds "$HOST:$CODE/data/part2/"
    rsync -az -e "$RSYNC_SSH" "$stage/PROVENANCE" "$HOST:$CODE/"
    rsync -az --delete -e "$RSYNC_SSH" "$stage/bayesnec/" "$HOST:$BASE/bayesnec-src/"
    have=$(remote "sha256sum $SIF 2>/dev/null | cut -d' ' -f1")
    if [ "$have" != "$SIF_SHA" ]; then
      : "${PART2_IMAGE_FROM:?set PART2_IMAGE_FROM in hpc/local.conf}"
      echo "==> copying the image on the cluster"
      remote "cp $PART2_IMAGE_FROM $SIF.tmp && [ \"\$(sha256sum $SIF.tmp | cut -d' ' -f1)\" = $SIF_SHA ] && mv $SIF.tmp $SIF"
    fi
    cat "$stage/PROVENANCE"
    ;;
  setup)
    dep=""; [ -n "${1:-}" ] && dep="--dependency=afterok:$1"
    remote "cd $CODE && sbatch --parsable --job-name=p2-setup --output=$BASE/logs/%x-%j.log $dep hpc/part2-setup.slurm"
    ;;
  pilot)
    t="${1:?time limit}"; dep=""; [ -n "${2:-}" ] && dep="--dependency=afterok:$2"
    remote "cd $CODE && sbatch --parsable --job-name=p2-pilot --time=$t --output=$BASE/logs/%x-%j.log --export=ALL,PART2_TASKS=pilot.txt,PART2_OUT=pilot $dep ${PART2_SBATCH_ARGS:-} hpc/part2-task.slurm"
    ;;
  array)
    name="${1:?armA, armB or armBrefit}"; t="${2:?time limit}"; dep=""
    [ -n "${3:-}" ] && dep="--dependency=$3"
    n=$(grep -c . "hpc/part2-tasks/$name.txt")
    idx="${PART2_ARRAY:-1-$n}"
    remote "cd $CODE && sbatch --parsable --job-name=p2-$name --array=$idx%$MAX_TASKS --time=$t --output=$BASE/logs/%x-%A_%a.log --export=ALL,PART2_TASKS=$name.txt,PART2_OUT=$(out_of "$name") $dep ${PART2_SBATCH_ARGS:-} hpc/part2-task.slurm"
    ;;
  average)
    name="${1:?armA or armB}"; t="${2:?time limit}"; dep=""
    [ -n "${3:-}" ] && dep="--dependency=$3"
    n=$(grep -c . "hpc/part2-tasks/$name.txt")
    idx="${PART2_ARRAY:-1-$n}"
    remote "cd $CODE && sbatch --parsable --job-name=p2-avg-$name --array=$idx%$MAX_TASKS --time=$t --output=$BASE/logs/%x-%A_%a.log --export=ALL,PART2_TASKS=$name.txt,PART2_OUT=$(out_of "$name") $dep ${PART2_SBATCH_ARGS:-} hpc/part2-average.slurm"
    ;;
  status)
    remote "squeue -u $RUSER -o '%.16i %.14j %.2t %.10M %.10l %R' | awk 'NR==1 || \$2 ~ /^p2-/'"
    remote "cd $BASE && for a in pilot armA armB; do [ -d \$a/summary ] || continue; echo \"\$a: \$(find \$a/summary -name 'rep_*_primary.rds' | wc -l) primary, \$(find \$a/summary -name 'rep_*_refit.rds' | wc -l) refit summaries, \$(find \$a/average -name 'rep_*.rds' 2>/dev/null | wc -l) averaged\"; done"
    ;;
  fetch)
    mkdir -p ignore/part2
    for a in pilot armA armB; do
      remote "[ -d $BASE/$a/summary ]" || continue
      rsync -az -e "$RSYNC_SSH" --include='*/' --include='*.rds' --exclude='*' \
        "$HOST:$BASE/$a/summary" "$HOST:$BASE/$a/priors" "ignore/part2/$a/"
      if remote "[ -d $BASE/$a/average ]"; then
        rsync -az -e "$RSYNC_SSH" "$HOST:$BASE/$a/average" "ignore/part2/$a/"
      fi
    done
    rsync -az -e "$RSYNC_SSH" "$HOST:$BASE/logs/" ignore/part2/logs/
    echo "fetched into ignore/part2/"
    ;;
  *)
    sed -n '2,17p' "$0"; exit 1 ;;
esac
