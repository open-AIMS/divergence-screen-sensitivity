# Write the sbc2 task files into hpc/sbc2-tasks/.
#
#   Rscript hpc/sbc2-tasks.R                          # pilot.txt
#   Rscript hpc/sbc2-tasks.R <pilot dir> [sources] [source=<tables file> ...]
#                                                     # blocks_<sources>.csv,
#                                                     # sbc2_<sources>.txt
#
# The pilot runs second fits of draws 1-10 of each cell whose first run is
# complete (sources part4 and part5) and is kept. With the fetched pilot
# (sbc/out/<cell>/draw_NNN.rds) the production file covers draws 11 to the
# first run's size of each cell of the named sources (comma-separated,
# default part4,part5), cycling through the cells block by block. A block is
# the number of draws expected to take about an hour: from the pilot's mean
# seconds where the cell was piloted, otherwise from the first run's
# default-route seconds (its collated table) times the pilot's ratio of
# second-run seconds to first-run default-route seconds. A first run not yet
# collated into data/ can be read from another tables file, such as its
# pilot's, with source=<tables file>.
for (f in c("R/simulate.R", "R/rules.R", "R/part3_sim.R", "R/part4_sim.R",
            "R/part4_sbc.R", "R/part5_sbc.R", "R/logaxis.R", "R/dense.R", "R/priorset.R",
            "R/sbc2.R")) source(f)
args <- commandArgs(trailingOnly = TRUE)
cells <- sbc2_cells()
out <- "hpc/sbc2-tasks"
dir.create(out, showWarnings = FALSE)
w <- function(x, name) {
  utils::write.table(x, file.path(out, name), quote = FALSE, row.names = FALSE,
                     col.names = FALSE)
}
pilot_draws <- 10L
pilot_sources <- c("part4", "part5")
pc <- cells[cells$source %in% pilot_sources, ]
w(data.frame(route = "C", name = pc$cell, from = 1L, to = pilot_draws), "pilot.txt")

if (length(args)) {
  sources <- if (length(args) >= 2) strsplit(args[2], ",")[[1]] else pilot_sources
  tables <- c(part4 = "data/part4/part4_tables.rds", part5 = "data/part5/part5_tables.rds",
              logaxis = "data/logaxis/logaxis_tables.rds",
              dense = "data/dense/dense_tables.rds",
              priorset = "data/priorset/priorset_tables.rds")
  for (a in grep("=", args[-(1:2)], value = TRUE)) {
    tables[[sub("=.*", "", a)]] <- sub("^[^=]*=", "", a)
  }
  # Mean default-route seconds of each cell's first run, per draw.
  first <- do.call(rbind, lapply(unique(c(pilot_sources, sources)), function(s) {
    d <- readRDS(tables[[s]])$sbc_diag
    d <- d[d$route == "primary" & d$cell %in% cells$cell[cells$source == s], ]
    stats::aggregate(elapsed_s ~ cell + i, d, sum)
  }))
  files <- list.files(file.path(args[1], "sbc", "out"), "^draw_[0-9]+\\.rds$",
                      recursive = TRUE, full.names = TRUE)
  pilot <- do.call(rbind, lapply(files, function(f) {
    o <- readRDS(f)
    data.frame(cell = o$cell, i = o$i, seconds = o$seconds)
  }))
  both <- merge(pilot, first, by = c("cell", "i"))
  ratio <- sum(both$seconds) / sum(both$elapsed_s)
  todo <- cells[cells$source %in% sources, ]
  est <- do.call(rbind, lapply(seq_len(nrow(todo)), function(k) {
    cl <- todo$cell[k]
    if (cl %in% pilot$cell) {
      data.frame(cell = cl, seconds = mean(pilot$seconds[pilot$cell == cl]), from = "pilot")
    } else {
      data.frame(cell = cl, seconds = ratio * mean(first$elapsed_s[first$cell == cl]),
                 from = "first run")
    }
  }))
  est$block <- pmin(50L, pmax(2L, as.integer(floor(3600 / est$seconds))))
  cat("second-run seconds over first-run default-route seconds:", round(ratio, 2), "\n")
  print(est)
  tag <- paste(sources, collapse = "-")
  utils::write.csv(est, file.path(out, paste0("blocks_", tag, ".csv")), row.names = FALSE)
  blk <- stats::setNames(est$block, est$cell)
  from <- ifelse(todo$source %in% pilot_sources, pilot_draws + 1L, 1L)
  lines <- do.call(rbind, lapply(seq_len(nrow(todo)), function(k) {
    st <- seq(from[k], todo$n_draws[k], by = blk[[todo$cell[k]]])
    data.frame(route = "C", name = todo$cell[k], from = st,
               to = pmin(st + blk[[todo$cell[k]]] - 1L, todo$n_draws[k]),
               pos = seq_along(st), k = k)
  }))
  w(lines[order(lines$pos, lines$k), c("route", "name", "from", "to")],
    paste0("sbc2_", tag, ".txt"))
}
