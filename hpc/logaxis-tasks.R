# Write the log-axis task files into hpc/logaxis-tasks/.
#
#   Rscript hpc/logaxis-tasks.R               # prep and the pilot files
#   Rscript hpc/logaxis-tasks.R <pilot dir>   # also blocks.csv, pipe.txt and sbc.txt
#
# The pilot fits datasets 1-5 of every pipeline scenario and draws 1-20 of
# every SBC cell, and is kept. Dataset 1 (pilot_pipe1.txt) compiles each
# scenario's programs into the seed cache before datasets 2-5
# (pilot_pipe2.txt) run in tasks of two. The pilot dir holds its fetched
# outputs (out/<scenario>/rep_NNN.rds and sbc/out/<cell>/draw_NNN.rds). A production
# block is the number of datasets or draws expected to take about an hour,
# from the pilot's mean seconds; dataset 1 of each scenario is left out of the
# mean because it compiles. SBC draws 21-200 of every cell come before 201-500.
for (f in c("R/simulate.R", "R/rules.R", "R/part3_sim.R", "R/part4_sim.R",
            "R/part4_sbc.R", "R/part5_sbc.R", "R/logaxis.R")) source(f)
args <- commandArgs(trailingOnly = TRUE)
design <- part2_read_design("data/part2/design.rds")
sc <- logaxis_scenarios(design)
cells <- logaxis_sbc_cells()
out <- "hpc/logaxis-tasks"
dir.create(out, showWarnings = FALSE)
w <- function(x, name) {
  utils::write.table(x, file.path(out, name), quote = FALSE, row.names = FALSE,
                     col.names = FALSE)
}
pilot_reps <- 5L
pilot_draws <- 20L
w(data.frame(route = "P", name = cells$cell, from = 0L, to = 0L), "prep.txt")
w(data.frame(route = "S", name = sc$scenario, from = 1L, to = 1L), "pilot_pipe1.txt")
w(data.frame(route = "S", name = rep(sc$scenario, each = 2), from = c(2L, 4L),
             to = c(3L, pilot_reps)), "pilot_pipe2.txt")
w(data.frame(route = "C", name = cells$cell, from = 1L, to = pilot_draws), "pilot_sbc.txt")

if (length(args)) {
  pipe <- do.call(rbind, lapply(list.files(file.path(args[1], "out"), "^rep_[0-9]+\\.rds$",
                                           recursive = TRUE, full.names = TRUE), function(f) {
    o <- readRDS(f)
    data.frame(name = o$scenario, i = o$rep,
               seconds = o$timing$fit_s + o$timing$refit_s + o$timing$average_s)
  }))
  sbc <- do.call(rbind, lapply(list.files(file.path(args[1], "sbc", "out"),
                                          "^draw_[0-9]+\\.rds$", recursive = TRUE,
                                          full.names = TRUE), function(f) {
    o <- readRDS(f)
    data.frame(name = o$cell, i = o$i, seconds = o$seconds)
  }))
  est <- rbind(
    cbind(stats::aggregate(seconds ~ name, pipe[pipe$i > 1, ], mean), route = "S"),
    cbind(stats::aggregate(seconds ~ name, sbc, mean), route = "C")
  )
  est$block <- ifelse(est$route == "S",
                      pmin(4L, pmax(1L, as.integer(floor(3600 / est$seconds)))),
                      pmin(50L, pmax(2L, as.integer(floor(3600 / est$seconds)))))
  utils::write.csv(est, file.path(out, "blocks.csv"), row.names = FALSE)
  print(est)
  blk <- stats::setNames(est$block, est$name)
  # Blocks of from:to of each name, cycled across names by block number.
  tier <- function(route, names, from, to) {
    do.call(rbind, lapply(seq_along(names), function(k) {
      st <- seq(from, to, by = blk[[names[k]]])
      data.frame(route = route, name = names[k], from = st,
                 to = pmin(st + blk[[names[k]]] - 1L, to), pos = seq_along(st), k = k)
    })) |> (\(d) d[order(d$pos, d$k), c("route", "name", "from", "to")])()
  }
  w(tier("S", sc$scenario, pilot_reps + 1L, 50L), "pipe.txt")
  w(rbind(tier("C", cells$cell, pilot_draws + 1L, 200L),
          tier("C", cells$cell, 201L, 500L)), "sbc.txt")
}
