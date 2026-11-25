# Running this compendium on the AIMS HPC

The cluster runs the computing of both parts in the image of the Hg_DGVs reanalysis,
which fixes R, cmdstan and every package except `bayesnec`. Each `bayesnec` commit
used (neither is on GitHub) is installed into a library of its own, which tasks load
read-only. Parts 1 and 2 ran at `bd160b83`, from `$BASE/lib-bd160b83` and
`$BASE/lib-bd160b83-part2`. Tasks submitted through `hpc/part3-hpc.sh` to the stored
analyses (`PART_DIR` part3, part4, part5 or logaxis) also load `lib-bd160b83-part2`,
so that a task run again matches their stored outputs; every other analysis loads the
production commit `d7dc65e8` (plan section 11) from `$BASE/lib-d7dc65e8`. `$BASE` is
`/export/scratch/<user>/divsens` unless `hpc/local.conf` sets it.

## The production library

```sh
hpc/lib-build.sh d7dc65e81876b3bf5e8e6a8635cfcf30aa4e534d          # stage and install
hpc/lib-build.sh d7dc65e81876b3bf5e8e6a8635cfcf30aa4e534d --check  # installed commit
```

`lib-build.sh` sends a `git archive` of the commit from `BAYESNEC_SRC`, with
`RemoteSha` added to its `DESCRIPTION`, and installs it inside the image named in
`hpc/part3-paths.sh`. That file names the commit each analysis directory loads
(`BAYESNEC_SHA`), and
`hpc/part3-job.slurm` stops a task whose library has another commit installed. A code
directory deployed before the change still names the old library, so deploy again
before submitting to it, and never while one of its arrays is running.

## Set-up

```sh
cp hpc/local.conf.example hpc/local.conf   # then edit HOST and SIF_SOURCE
hpc/setup-hpc.sh                           # copy the image, stage bayesnec, submit the install job
hpc/setup-hpc.sh --check                   # image digest and installed commit
```

`setup-hpc.sh` copies the image on the cluster into `$BASE/image/divsens.sif` and
checks its SHA-256 against `SIF_SHA256`, so that a rebuild of the reanalysis image
does not change the image used here. It sends a `git archive` of the pinned commit
from the local `bayesnec` checkout and submits `hpc/setup.sbatch`, a 30-minute job
that installs it with `R CMD INSTALL --library=`.

## Part 1

```sh
hpc/part1-hpc.sh submit 15                       # one record first; inspect its output
hpc/part1-hpc.sh submit 1-14,16-51 --hold        # the rest, held, at most MAX_TASKS (8) at once
ssh <host> scontrol release <job id>             # once the first output has been read
hpc/part1-hpc.sh status <job id>
hpc/part1-hpc.sh fetch                           # into data/part1/; conc_scale into both keys
```

Task *n* reads record `R<n>` from the snapshot `$BASE/fits/Rxx/`, after checking every
file it reads against `$BASE/private/snapshot.sha256`. It runs on four cores with 16 GB
and a two-hour limit, so that it can start between the long jobs that occupy most of
the cluster. It writes `$BASE/part1/Rxx.rds`, `$BASE/part1/noise/Rxx.rds`, and the
record's `conc_scale` into `$BASE/private/conc_scale/`, which is never copied into
the repository. Logs are in `$BASE/part1/logs/`.

`fetch` copies the record files into `data/part1/`, combines the noise files into
`data/part1/noise.rds`, adds `conc_scale` and `x_fit` to the local key
`private/record_key.csv`, and replaces the cluster copy of the key with it after
checking that the two copies were identical before.

`ssh` inside a `while read` loop needs `-n`, which `remote()` in `hpc/common.sh`
passes. `jq` is not installed on the login node, and `sacct` is found only in a login
shell (`bash -lc`).
