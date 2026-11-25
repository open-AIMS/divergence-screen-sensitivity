# Write the stacking task files into hpc/stacking-tasks/.
#
#   Rscript hpc/stacking-tasks.R                # pilot.txt
#   Rscript hpc/stacking-tasks.R <timing dir>   # also blocks.csv and stacking.txt
#
# The pilot read datasets 1-5 of each of the four stored scenarios. Its
# outputs were set aside because their draw-index seeds were faulty, and serve
# for timing only. The production file covers datasets 1-50 in blocks
# expected to take about an hour, from the mean seconds per dataset in
# out/<scenario>/rep_NNN.rds of the timing dir. The log-axis datasets are read
# only after the log-axis run has written them.
for (f in c("R/stacking.R")) source(f)
args <- commandArgs(trailingOnly = TRUE)
sc <- stacking_scenarios()
out <- "hpc/stacking-tasks"
dir.create(out, showWarnings = FALSE)
w <- function(x, name) {
  utils::write.table(x, file.path(out, name), quote = FALSE, row.names = FALSE,
                     col.names = FALSE)
}
pilot_reps <- 5L
n_reps <- 50L
w(data.frame(route = "S", name = sc$scenario, from = 1L, to = pilot_reps), "pilot.txt")

if (length(args)) {
  files <- list.files(file.path(args[1], "out"), "^rep_[0-9]+\\.rds$", recursive = TRUE,
                      full.names = TRUE)
  pilot <- do.call(rbind, lapply(files, function(f) {
    o <- readRDS(f)
    data.frame(name = o$scenario, i = o$rep, seconds = o$seconds)
  }))
  est <- stats::aggregate(seconds ~ name, pilot, mean)
  est$block <- pmin(15L, pmax(1L, as.integer(floor(3600 / est$seconds))))
  utils::write.csv(est, file.path(out, "blocks.csv"), row.names = FALSE)
  print(est)
  blk <- stats::setNames(est$block, est$name)
  lines <- do.call(rbind, lapply(seq_len(nrow(sc)), function(k) {
    st <- seq(1L, n_reps, by = blk[[sc$scenario[k]]])
    data.frame(route = "S", name = sc$scenario[k], from = st,
               to = pmin(st + blk[[sc$scenario[k]]] - 1L, n_reps), pos = seq_along(st), k = k)
  }))
  w(lines[order(lines$pos, lines$k), c("route", "name", "from", "to")], "stacking.txt")
}
