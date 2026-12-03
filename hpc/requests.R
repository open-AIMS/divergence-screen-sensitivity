# Record the memory and time requests of every production task file, with the
# pilot peaks and means they come from (plan section 12, item 9).
#
#   Rscript hpc/requests.R
#
# Writes hpc/<analysis>-tasks/requests.csv for the dense, priorset, sbc2,
# stacking, recfit, families and betaprior task files. Seconds per dataset or draw are the pilot means in the
# task directory's blocks file, or for a file listed in `measured` the means
# of its production run; a prep line takes about a minute (32-56 s in
# the dense and prior-set pilots). Peak memory is the largest MaxRSS (sacct)
# of the jobs named, in GiB: the pilot's, or for stacking.txt its production
# jobs, whose figures its pilot_* columns then give. The memory request is at
# least 25% above it, in whole GiB (`--mem` takes G as GiB), and not below
# the floor listed, which keeps room where a production block is longer than
# the pilot's. The time limit is at least twice the longest block's expected
# run time, rounded up to half an hour, and at least an hour (half an hour for
# prep). It is then multiplied by the row's time_factor and rounded up to half
# an hour again; families and betaprior take 1.5 (plan section 12, item 9).
# `hpc/part3-hpc.sh submit` reads both from the table. recfit's
# pipe_superseded.txt has no row, so that `submit` refuses it.
peaks <- utils::read.csv(text = "
dir,file,floor_gb,peak_gib,time_factor,peak_jobs
dense,prep.txt,6,2.53,1,953474
dense,pipe.txt,16,14.19,1,953475 953503
dense,single.txt,4,1.86,1,953502
dense,single_d1r3.txt,4,2.54,1,957542
dense,sbc.txt,8,3.89,1,953504
dense,fine_first.txt,16,14.16,1,957176 957177
dense,fine.txt,16,14.16,1,957176 957177
priorset,prep.txt,4,0.96,1,957312
priorset,pipe.txt,16,13.34,1,957321 957346
priorset,pipe_dense.txt,20,18.18,1,957321 957346
priorset,pipe_bin.txt,16,13.71,1,957330 957347
priorset,single.txt,4,2.53,1,957331
priorset,sbc.txt,8,5.58,1,957348
sbc2,sbc2_part4-part5.txt,6,2.63,1,953506
sbc2,sbc2_priorset.txt,6,2.63,1,953506
sbc2,sbc2_logaxis.txt,6,2.63,1,953506
sbc2,sbc2_dense.txt,6,2.63,1,953506
stacking,stacking.txt,10,18.48,1,957990 959818
recfit,prep.txt,4,2.80,1,957580
recfit,pipe.txt,16,9.56,1,957579
recfit,sbc.txt,6,2.61,1,957587
families,prep.txt,4,2.83,1.5,958515
families,pipe.txt,16,12.71,1.5,958516 958519
families,pipe_all.txt,24,15.74,1.5,958517 958520
families,sbc.txt,8,6.32,1.5,958518 960037
families,sbc2.txt,6,1.95,1.5,958521
families,pipe_nb900.txt,16,11.83,1.5,968485 968486
betaprior,prep.txt,4,2.86,1.5,968501
betaprior,pipe.txt,16,17.09,1.5,968502 968512
betaprior,sbc.txt,6,1.75,1.5,968511
betaprior,sbc2.txt,6,1.70,1.5,968516
", stringsAsFactors = FALSE)
# Means by scenario of `meta$seconds` in data/stacking/stacking_tables.rds. Keep
# them here, not in blocks.csv, whose blocks define the stacking.txt that ran.
measured <- utils::read.csv(text = "
dir,file,name,seconds
stacking,stacking.txt,B_T1,650.187
stacking,stacking.txt,B_T2,604.051
stacking,stacking.txt,T1_geo_r3_p70_log,501.198
stacking,stacking.txt,T2_geo_r3_p70_log,517.085
", stringsAsFactors = FALSE)
blocks <- c(dense = "blocks.csv", priorset = "blocks.csv", stacking = "blocks.csv",
            recfit = "blocks.csv", families = "blocks.csv", betaprior = "blocks.csv")
# A file whose blocks are in a file of its own.
file_blocks <- c(pipe_nb900.txt = "blocks_nb900.csv")
sbc2_blocks <- c("sbc2_part4-part5.txt" = "blocks_part4-part5.csv",
                 "sbc2_priorset.txt" = "blocks_priorset.csv",
                 "sbc2_logaxis.txt" = "blocks_logaxis.csv",
                 "sbc2_dense.txt" = "blocks_dense.csv")
hms <- function(min) sprintf("%d:%02d:00", min %/% 60, min %% 60)
rows <- lapply(seq_len(nrow(peaks)), function(k) {
  p <- peaks[k, ]
  dir <- file.path("hpc", paste0(p$dir, "-tasks"))
  t <- utils::read.table(file.path(dir, p$file), col.names = c("route", "name", "from", "to"),
                         stringsAsFactors = FALSE)
  units <- t$to - t$from + 1L
  if (p$file == "prep.txt") {
    sec <- rep(60, nrow(t))
    units <- rep(1L, nrow(t))
  } else {
    bf <- if (p$dir == "sbc2") {
      sbc2_blocks[[p$file]]
    } else if (p$file %in% names(file_blocks)) {
      file_blocks[[p$file]]
    } else {
      blocks[[p$dir]]
    }
    b <- measured[measured$dir == p$dir & measured$file == p$file, c("name", "seconds")]
    if (!nrow(b)) b <- utils::read.csv(file.path(dir, bf), stringsAsFactors = FALSE)
    key <- if ("cell" %in% names(b)) b$cell else b$name
    want <- t$name
    # A name with blocks under two routes, such as the first and second SBC
    # runs of families, is matched with its route.
    if ("route" %in% names(b) && anyDuplicated(key)) {
      key <- paste(b$route, key)
      want <- paste(t$route, t$name)
    }
    sec <- b$seconds[match(want, key)]
    if (anyNA(sec)) stop("no pilot seconds for ", p$file, ": ",
                         paste(unique(t$name[is.na(sec)]), collapse = ", "))
  }
  block_min <- units * sec / 60
  floor_min <- if (p$file == "prep.txt") 30 else 60
  limit <- max(floor_min, 30 * ceiling(2 * max(block_min) / 30))
  limit <- 30 * ceiling(p$time_factor * limit / 30)
  data.frame(file = p$file, tasks = nrow(t), units = sum(units),
             seconds_per_unit = round(sum(units * sec) / sum(units), 1),
             mean_block_min = round(mean(block_min), 1),
             max_block_min = round(max(block_min), 1),
             task_hours = round(sum(units * sec) / 3600, 1),
             time_limit = hms(limit),
             memory_gb = max(p$floor_gb, ceiling(1.25 * p$peak_gib)),
             pilot_peak_gib = p$peak_gib,
             pilot_jobs = p$peak_jobs, stringsAsFactors = FALSE)
})
out <- do.call(rbind, rows)
out$dir <- peaks$dir
for (d in unique(out$dir)) {
  utils::write.csv(out[out$dir == d, setdiff(names(out), "dir")],
                   file.path("hpc", paste0(d, "-tasks"), "requests.csv"), row.names = FALSE)
}
print(out[, c("dir", "file", "tasks", "units", "task_hours", "mean_block_min",
              "max_block_min", "time_limit", "memory_gb", "pilot_peak_gib")], row.names = FALSE)
tot <- tapply(out$task_hours, out$dir, sum)
print(round(tot, 1))
cat("total task-hours:", round(sum(out$task_hours), 1), "\n")
