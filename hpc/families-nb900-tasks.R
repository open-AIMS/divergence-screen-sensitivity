# Write the task files of the low-noise negative binomial cell into
# hpc/families-tasks/, for hpc/families-run.R (route S).
#
#   Rscript hpc/families-nb900-tasks.R [<timing dir> ...] [done=<dir>]
#
# pilot_nb900_1.txt fits dataset 1 of each scenario, which compiles its
# programs into the seed cache, and must finish before pilot_nb900_2.txt fits
# datasets 2 and 3. pipe_nb900.txt holds the remaining datasets, from the first
# of each scenario not yet in done=<dir> (default ignore/families) to 50. A
# block is the number of datasets expected to take about an hour, at most 4.
# Without a timing dir, the seconds per dataset are the production means of
# the negative binomial cell of the same truth and prior set
# (data/families/families_tables.rds, datasets 2-50). With timing dirs (the
# fetched pilot outputs), they are the pilot means without dataset 1, and a
# block leaves a minute of its hour for compiling. Writes blocks_nb900.csv,
# which hpc/requests.R reads for pipe_nb900.txt.
for (f in c("R/simulate.R", "R/rules.R", "R/part2_average.R", "R/part3_sim.R",
            "R/part3_run.R", "R/part2_run.R", "R/part4_sim.R", "R/part4_sbc.R",
            "R/part5_sbc.R", "R/logaxis.R", "R/dense.R", "R/priorset.R", "R/sbc2.R",
            "R/families.R")) source(f)
args <- commandArgs(trailingOnly = TRUE)
design <- part2_read_design("data/part2/design.rds")
sc <- families_scenarios(design)
tag <- paste0("_", families_nb_low$tag, "_")
low <- sc$scenario[grepl(tag, sc$scenario, fixed = TRUE)]
out <- "hpc/families-tasks"
w <- function(x, name) {
  utils::write.table(x, file.path(out, name), quote = FALSE, row.names = FALSE,
                     col.names = FALSE)
}
w(data.frame(route = "S", name = low, from = 1L, to = 1L), "pilot_nb900_1.txt")
w(data.frame(route = "S", name = rep(low, each = 2), from = 2:3, to = 2:3),
  "pilot_nb900_2.txt")

done_dir <- "ignore/families"
for (a in grep("^done=", args, value = TRUE)) done_dir <- sub("^done=", "", a)
timing_dirs <- grep("^done=", args, value = TRUE, invert = TRUE)
if (length(timing_dirs)) {
  files <- unlist(lapply(timing_dirs, function(d) {
    list.files(file.path(d, "out"), "^rep_[0-9]+\\.rds$", recursive = TRUE, full.names = TRUE)
  }))
  t <- do.call(rbind, lapply(files, function(f) {
    o <- readRDS(f)
    data.frame(name = o$scenario, i = o$rep,
               seconds = o$timing$fit_s + o$timing$refit_s + o$timing$average_s)
  }))
  t <- t[t$name %in% low & t$i > 1, ]
  est <- stats::aggregate(seconds ~ name, t, mean)
  est$from <- "pilot"
} else {
  fits <- readRDS("data/families/families_tables.rds")$fits
  fits$seconds <- fits$fit_s + fits$refit_s + fits$average_s
  near <- sub(tag, "_nb_", low, fixed = TRUE)
  m <- stats::aggregate(seconds ~ scenario, fits[fits$scenario %in% near & fits$rep > 1, ],
                        mean)
  est <- data.frame(name = low, seconds = m$seconds[match(near, m$scenario)],
                    from = paste0("estimate: production ", near))
}
lacking <- setdiff(low, est$name[!is.na(est$seconds)])
if (length(lacking)) stop("no seconds for ", paste(lacking, collapse = ", "))
hour <- if (length(timing_dirs)) 3600 - 60 else 3600
est$route <- "S"
est$block <- pmin(4L, pmax(1L, as.integer(floor(hour / est$seconds))))
est <- est[order(est$name), c("name", "route", "seconds", "block", "from")]
utils::write.csv(est, file.path(out, "blocks_nb900.csv"), row.names = FALSE)
print(est, row.names = FALSE)

f <- list.files(file.path(done_dir, "out"), "^rep_[0-9]+\\.rds$", recursive = TRUE)
done <- data.frame(name = basename(dirname(f)),
                   i = as.integer(sub("^rep_([0-9]+)\\.rds$", "\\1", basename(f))))
blk <- stats::setNames(est$block, est$name)
# Blocks of each scenario, cycled across scenarios by block number.
pipe <- do.call(rbind, lapply(seq_along(low), function(k) {
  from <- min(setdiff(seq_len(1000L), done$i[done$name == low[k]]))
  if (from > families_n_datasets) return(NULL)
  st <- seq(from, families_n_datasets, by = blk[[low[k]]])
  data.frame(route = "S", name = low[k], from = st,
             to = pmin(st + blk[[low[k]]] - 1L, families_n_datasets), pos = seq_along(st),
             k = k)
}))
pipe <- pipe[order(pipe$pos, pipe$k), c("route", "name", "from", "to")]
w(pipe, "pipe_nb900.txt")
cat("pipe_nb900.txt:", nrow(pipe), "tasks,", sum(pipe$to - pipe$from + 1L), "datasets,",
    round(sum((pipe$to - pipe$from + 1L) * est$seconds[match(pipe$name, est$name)]) / 3600, 1),
    "task-hours\n")
