#!/bin/bash
# Part 3 on the AIMS HPC: deploy, submit, check and fetch.
#
#   hpc/part3-hpc.sh deploy
#   hpc/part3-hpc.sh job <name> <script> <time> <cpus> [args] [-- sbatch options]
#   hpc/part3-hpc.sh array <name> <script> <task file> <time> [-- sbatch options]
#   hpc/part3-hpc.sh submit <name> <script> <task file> [-- sbatch options]
#   hpc/part3-hpc.sh status
#   hpc/part3-hpc.sh fetch
#
# `job` runs one R script in the image; `array` runs one task per line of a task
# file under hpc/part3-tasks/, passing the file and the line number to the
# script; `submit` does the same with the time limit and memory recorded for
# that file in $TASKDIR/requests.csv (written by hpc/requests.R), and stops if
# the file is not listed there. Job names are prefixed with p3-. Arrays run at most MAX_TASKS (8) at
# once. PART3_STAN_CACHE sets the compiled-program cache of an array (the pilot
# writes to the shared seed cache). Settings are in hpc/local.conf, as for Part 2.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")/.."

# shellcheck source=/dev/null
[ -f hpc/local.conf ] && . ./hpc/local.conf
: "${HOST:?set HOST in hpc/local.conf}"
MAX_TASKS="${MAX_TASKS:-8}"
# Part 4 reuses this driver: PART_DIR=part4 PFX=p4 TASKDIR=hpc/part4-tasks.
PFX="${PFX:-p3}"
TASKDIR="${TASKDIR:-hpc/part3-tasks}"
SSH_ARGS=(-o BatchMode=yes -o UpdateHostKeys=no -o LogLevel=ERROR)
RSYNC_SSH="ssh -o BatchMode=yes -o UpdateHostKeys=no -o LogLevel=ERROR"
remote() { ssh -n "${SSH_ARGS[@]}" "$HOST" "module load slurm >/dev/null 2>&1 || true; $*"; }

RUSER=$(remote 'echo $USER')
BASE="/export/scratch/$RUSER/divsens/${PART_DIR:-part3}"
CODE="$BASE/code"

cmd="${1:-}"; shift || true
case "$cmd" in
  deploy)
    dirty=$(git status --porcelain -- R hpc data/part2 data/part3 | wc -l)
    # shellcheck source=hpc/part3-paths.sh
    sha=$(. hpc/part3-paths.sh; echo "$BAYESNEC_SHA")
    remote "mkdir -p $CODE/data/part2 $CODE/data/part3 $BASE/logs"
    rsync -az --delete -e "$RSYNC_SSH" --exclude local.conf R hpc DESCRIPTION "$HOST:$CODE/"
    rsync -az -e "$RSYNC_SSH" data/part2/design.rds "$HOST:$CODE/data/part2/"
    printf 'deploy: %s\ncompendium_commit: %s (%s changed or new file(s) under R/, hpc/ and data/)\nbayesnec_commit: %s\n' \
      "$(date -Is)" "$(git rev-parse HEAD)" "$dirty" "$sha" | ssh "${SSH_ARGS[@]}" "$HOST" "cat > $CODE/PROVENANCE"
    remote "cat $CODE/PROVENANCE"
    ;;
  job)
    name="$1"; script="$2"; t="$3"; cpus="$4"; shift 4
    args=""; extra=""
    while [ $# -gt 0 ] && [ "$1" != "--" ]; do args="$args $1"; shift; done
    [ "${1:-}" = "--" ] && { shift; extra="$*"; }
    remote "cd $CODE && sbatch --parsable --job-name=$PFX-$name --time=$t --cpus-per-task=$cpus --output=$BASE/logs/%x-%j.log --export=ALL,PART3_SCRIPT=$script,PART3_ARGS='${args# }' $extra hpc/part3-job.slurm"
    ;;
  array|submit)
    if [ "$cmd" = submit ]; then
      name="$1"; script="$2"; tasks="$3"; shift 3
      req="$TASKDIR/requests.csv"
      [ -f "$req" ] || { echo "no $req" >&2; exit 1; }
      line=$(awk -F, -v f="$tasks" 'NR == 1 { for (i = 1; i <= NF; i++) { gsub(/"/, "", $i); h[$i] = i }; next }
        { gsub(/"/, ""); if ($h["file"] == f) print $h["time_limit"], $h["memory_gb"] }' "$req")
      [ -n "$line" ] || { echo "$tasks is not listed in $req" >&2; exit 1; }
      t="${line% *}"; mem="${line#* }"
      echo "requests from $req: --time=$t --mem=${mem}G" >&2
    else
      name="$1"; script="$2"; tasks="$3"; t="$4"; shift 4; mem=""
    fi
    extra=""; [ "${1:-}" = "--" ] && { shift; extra="$*"; }
    [ -n "$mem" ] && extra="--mem=${mem}G $extra"
    n=$(grep -c . "$TASKDIR/$tasks")
    idx="${PART3_ARRAY:-1-$n}"
    cache_env=""
    [ -n "${PART3_STAN_CACHE:-}" ] && cache_env=",PART3_STAN_CACHE=$PART3_STAN_CACHE"
    remote "cd $CODE && sbatch --parsable --job-name=$PFX-$name --array=$idx%$MAX_TASKS --time=$t --cpus-per-task=4 --output=$BASE/logs/%x-%A_%a.log --export=ALL,PART3_SCRIPT=$script,PART3_ARGS='$TASKDIR/$tasks @ID@'$cache_env $extra hpc/part3-job.slurm"
    ;;
  status)
    remote "squeue -u $RUSER -o '%.16i %.14j %.2t %.10M %.10l %R' | awk 'NR==1 || \$2 ~ /^$PFX-/'"
    remote "cd $BASE && for d in out armB_rules sbc/out; do [ -d \$d ] && echo \"\$d: \$(find \$d -name '*_[0-9]*.rds' | wc -l) files\"; done; true"
    ;;
  fetch)
    LOCAL="ignore/$(basename "$BASE")"
    mkdir -p "$LOCAL"
    for d in out armB_rules priors sbc beta_post; do
      if remote "[ -d $BASE/$d ]"; then
        rsync -az -e "$RSYNC_SSH" "$HOST:$BASE/$d" "$LOCAL/"
      fi
    done
    remote "[ -f $BASE/designs.rds ]" && rsync -az -e "$RSYNC_SSH" "$HOST:$BASE/designs.rds" "$LOCAL/"
    rsync -az -e "$RSYNC_SSH" "$HOST:$BASE/logs/" "$LOCAL/logs/"
    echo "fetched into $LOCAL/"
    ;;
  *)
    sed -n '2,14p' "$0"; exit 1 ;;
esac
