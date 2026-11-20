# Sourced by the hpc/*-hpc.sh scripts. Reads hpc/local.conf and defines
# remote(), RUSER, BASE, PARTITION and MAX_TASKS.
# shellcheck shell=bash
cd "$(dirname "${BASH_SOURCE[0]}")/.."
[ -f hpc/local.conf ] || { echo "copy hpc/local.conf.example to hpc/local.conf" >&2; exit 1; }
# shellcheck source=/dev/null
. ./hpc/local.conf
: "${HOST:?set HOST in hpc/local.conf}"
SSH_ARGS=(-o BatchMode=yes -o UpdateHostKeys=no -o LogLevel=ERROR)
RSYNC_SSH="ssh -o BatchMode=yes -o UpdateHostKeys=no -o LogLevel=ERROR"
# -n: inside a `while read` loop ssh would otherwise read the loop's input.
# sacct is not found by this route; call it as remote "bash -lc 'sacct ...'".
remote() { ssh -n "${SSH_ARGS[@]}" "$HOST" "module load slurm >/dev/null 2>&1 || true; $*"; }
RUSER=$(ssh -n "${SSH_ARGS[@]}" "$HOST" 'echo $USER')
[ -n "$RUSER" ] || { echo "could not establish the HPC user" >&2; exit 1; }
BASE="${BASE:-/export/scratch/$RUSER/divsens}"
case "$BASE" in
  /export/scratch/"$RUSER"/*) ;;
  *) echo "BASE must be under /export/scratch/$RUSER" >&2; exit 1 ;;
esac
PARTITION="${PARTITION:-cpuq}"
MAX_TASKS="${MAX_TASKS:-8}"
BAYESNEC_SHA="${BAYESNEC_SHA:-bd160b83}"
LIB="$BASE/lib-$BAYESNEC_SHA"
