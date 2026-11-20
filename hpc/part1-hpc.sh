#!/bin/bash
# Part 1 on the cluster: one array task per record (R01-R51).
#   hpc/part1-hpc.sh submit 15          # deploy the code, submit task 15 only
#   hpc/part1-hpc.sh submit 1-51        # deploy, submit the array (MAX_TASKS at once)
#   hpc/part1-hpc.sh submit 1-14,16-51 --after <job id>
#   hpc/part1-hpc.sh submit 1-14,16-51 --hold   # queued; scontrol release <job id> on the login node
#   hpc/part1-hpc.sh deploy             # copy R/ and hpc/ only, e.g. before held tasks start
#   hpc/part1-hpc.sh status <job id>    # sacct summary of the tasks
#   hpc/part1-hpc.sh fetch              # outputs into data/part1/, conc_scale into the keys
# Needs hpc/setup-hpc.sh to have run once. See hpc/README.md.
set -euo pipefail
# shellcheck source=hpc/common.sh
. "$(dirname "${BASH_SOURCE[0]}")/common.sh"
cmd="${1:-}"; shift || true

case "$cmd" in
  submit)
    tasks="${1:?give the task range, e.g. 15 or 1-51}"; shift
    dep=""
    while [ $# -gt 0 ]; do
      case "$1" in
        --after) dep="$dep --dependency=afterok:${2:?}"; shift 2 ;;
        --hold) dep="$dep --hold"; shift ;;
        *) echo "unknown option $1" >&2; exit 1 ;;
      esac
    done
    remote "test -f $LIB/SHA" || { echo "bayesnec is not installed in $LIB; run hpc/setup-hpc.sh" >&2; exit 1; }
    rsync -az --delete -e "$RSYNC_SSH" --exclude local.conf ./R ./hpc ./DESCRIPTION "$HOST:$BASE/code/"
    remote "mkdir -p $BASE/part1/logs $BASE/part1/noise"
    job=$(remote "cd $BASE && sbatch --parsable --partition=$PARTITION --array=$tasks%$MAX_TASKS $dep --export=ALL,DIVSENS_BASE=$BASE,DIVSENS_SHA=$BAYESNEC_SHA code/hpc/run.part1")
    echo "submitted Part 1 tasks $tasks as job $job"
    ;;
  deploy)
    rsync -az --delete -e "$RSYNC_SSH" --exclude local.conf ./R ./hpc ./DESCRIPTION "$HOST:$BASE/code/"
    echo "deployed R/ and hpc/ to $BASE/code"
    ;;
  status)
    job="${1:?give the job id}"
    remote "bash -lc 'sacct -j $job -X -n -P -o JobID,State,Elapsed,MaxRSS,ExitCode'"
    ;;
  fetch)
    mkdir -p data/part1 private
    tmp=$(mktemp -d); trap 'rm -rf "$tmp"' EXIT
    rsync -az -e "$RSYNC_SSH" --include='R[0-9][0-9].rds' --include='noise/' \
      --include='noise/R[0-9][0-9].rds' --exclude='*' "$HOST:$BASE/part1/" "$tmp/"
    rsync -az -e "$RSYNC_SSH" "$HOST:$BASE/private/conc_scale/" "$tmp/conc_scale/"
    cp "$tmp"/R[0-9][0-9].rds data/part1/ 2>/dev/null || true
    sha256sum private/record_key.csv | cut -d' ' -f1 > "$tmp/local.sha"
    # One noise file for the whole set, and conc_scale into both keys.
    Rscript --vanilla - "$tmp" <<'EOF'
tmp <- commandArgs(TRUE)[1]
files <- list.files(file.path(tmp, "noise"), "^R[0-9]{2}\\.rds$", full.names = TRUE)
nz <- lapply(files, readRDS)
noise <- list(
  weights = do.call(rbind, lapply(nz, `[[`, "weights")),
  estimates = do.call(rbind, lapply(nz, `[[`, "estimates"))
)
saveRDS(noise, "data/part1/noise.rds")
cs <- do.call(rbind, lapply(list.files(file.path(tmp, "conc_scale"), "\\.csv$",
                                       full.names = TRUE), utils::read.csv))
key <- utils::read.csv("private/record_key.csv", stringsAsFactors = FALSE)
key$conc_scale <- cs$conc_scale[match(key$anon_id, cs$anon_id)]
key$x_fit <- cs$x_fit[match(key$anon_id, cs$anon_id)]
utils::write.csv(key, "private/record_key.csv", row.names = FALSE)
cat(length(files), "noise files;", sum(!is.na(key$conc_scale)), "records with conc_scale\n")
EOF
    # The two copies of the key are identical apart from these columns, so the
    # merged local key replaces the cluster copy, after checking that it was
    # the copy this run started from.
    remote "sha256sum $BASE/private/record_key.csv" | cut -d' ' -f1 > "$tmp/remote.sha"
    [ "$(cat "$tmp/remote.sha")" = "$(cat "$tmp/local.sha")" ] || {
      echo "the cluster key differs from the local key; not replaced" >&2; exit 1; }
    rsync -a -e "$RSYNC_SSH" --chmod=F600 private/record_key.csv "$HOST:$BASE/private/record_key.csv"
    echo "fetched $(ls data/part1/R[0-9][0-9].rds 2>/dev/null | wc -l) record file(s) into data/part1/"
    ;;
  *)
    sed -n '2,10p' "$0"; exit 1 ;;
esac
