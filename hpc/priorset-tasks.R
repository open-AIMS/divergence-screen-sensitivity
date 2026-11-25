# Write the prior-set task files into hpc/priorset-tasks/.
#
#   Rscript hpc/priorset-tasks.R               # prep and the pilot files
#   Rscript hpc/priorset-tasks.R <pilot dir>   # also blocks.csv and the
#                                              # production files
#
# The pilot fits datasets 1-2 of every model-average (S) and single-equation
# (A) variant and draws 1-20 of every SBC variant, and is kept. Dataset 1 of a
# model-average variant (pilot_pipe1*.txt) compiles its programs into the seed
# cache before dataset 2 (pilot_pipe2*.txt) runs; a single-equation variant
# runs datasets 1-2 in one task (pilot_single.txt). Binomial variants are in
# files of their own (*_bin.txt), which take more memory, and in production so
# are the dense and fine variants (pipe_dense.txt), which take the most. The
# pilot dir holds
# the fetched outputs (out/<scenario>/rep_NNN.rds and
# sbc/out/<cell>/draw_NNN.rds). A production block is the number of datasets
# or draws expected to take about an hour, from the pilot's mean seconds
# without dataset 1, which compiles; each name starts at its first dataset or
# draw the pilot did not write. SBC draws 21-200 of every cell come before
# 201-500.
for (f in c("R/simulate.R", "R/rules.R", "R/part2_average.R", "R/part3_sim.R",
            "R/part3_run.R", "R/part2_run.R", "R/part4_sim.R", "R/part4_sbc.R",
            "R/part5_sbc.R", "R/logaxis.R", "R/dense.R", "R/priorset.R")) source(f)
args <- commandArgs(trailingOnly = TRUE)
design <- part2_read_design("data/part2/design.rds")
sc <- priorset_scenarios(design)
sa <- priorset_a_scenarios(design)
cells <- priorset_sbc_cells(design)
out <- "hpc/priorset-tasks"
dir.create(out, showWarnings = FALSE)
w <- function(x, name) {
  utils::write.table(x, file.path(out, name), quote = FALSE, row.names = FALSE,
                     col.names = FALSE)
}
pilot_reps <- 2L
pilot_draws <- 20L
n_sbc <- 500L
bin <- sc$family == "binomial"
w(data.frame(route = "P", name = cells$cell, from = 0L, to = 0L), "prep.txt")
w(data.frame(route = "S", name = sc$scenario[!bin], from = 1L, to = 1L), "pilot_pipe1.txt")
w(data.frame(route = "S", name = sc$scenario[bin], from = 1L, to = 1L), "pilot_pipe1_bin.txt")
w(data.frame(route = "S", name = sc$scenario[!bin], from = 2L, to = 2L), "pilot_pipe2.txt")
w(data.frame(route = "S", name = sc$scenario[bin], from = 2L, to = 2L), "pilot_pipe2_bin.txt")
w(data.frame(route = "A", name = sa$scenario, from = 1L, to = pilot_reps), "pilot_single.txt")
w(data.frame(route = "C", name = cells$cell, from = 1L, to = pilot_draws), "pilot_sbc.txt")

if (length(args)) {
  read_dir <- function(dir, pattern, fun) {
    files <- list.files(dir, pattern, recursive = TRUE, full.names = TRUE)
    do.call(rbind, lapply(files, function(f) fun(readRDS(f))))
  }
  pipe <- read_dir(file.path(args[1], "out"), "^rep_[0-9]+\\.rds$", function(o) {
    s <- if (identical(o$arm, "A")) {
      sum(o$timing$elapsed_s) + o$timing$score_s[1]
    } else {
      o$timing$fit_s + o$timing$refit_s + o$timing$average_s
    }
    data.frame(name = o$scenario, route = if (identical(o$arm, "A")) "A" else "S",
               i = o$rep, seconds = s)
  })
  sbc <- read_dir(file.path(args[1], "sbc", "out"), "^draw_[0-9]+\\.rds$", function(o) {
    data.frame(name = o$cell, route = "C", i = o$i, seconds = o$seconds)
  })
  est <- rbind(stats::aggregate(seconds ~ name + route, pipe[pipe$i > 1, ], mean),
               stats::aggregate(seconds ~ name + route, sbc, mean))
  cap <- c(S = 4L, A = 25L, C = 50L)
  est$block <- pmin(cap[est$route], pmax(ifelse(est$route == "C", 2L, 1L),
                                         as.integer(floor(3600 / est$seconds))))
  utils::write.csv(est, file.path(out, "blocks.csv"), row.names = FALSE)
  print(est)
  blk <- stats::setNames(est$block, est$name)
  done <- rbind(pipe[, c("name", "i")], sbc[, c("name", "i")])
  first_missing <- function(name, upto) {
    min(setdiff(seq_len(upto + 1L), done$i[done$name == name]))
  }
  from <- function(names, upto) vapply(names, first_missing, integer(1), upto = upto)
  # Blocks of from:to of each name, cycled across names by block number.
  tier <- function(route, names, from, to) {
    to <- rep_len(to, length(names))
    do.call(rbind, lapply(seq_along(names), function(k) {
      if (from[k] > to[k]) return(NULL)
      st <- seq(from[k], to[k], by = blk[[names[k]]])
      data.frame(route = route, name = names[k], from = st,
                 to = pmin(st + blk[[names[k]]] - 1L, to[k]), pos = seq_along(st), k = k)
    })) |> (\(d) d[order(d$pos, d$k), c("route", "name", "from", "to")])()
  }
  big <- grepl("^(dense|fine)_", sc$cell)
  rest <- !bin & !big
  w(tier("S", sc$scenario[rest], from(sc$scenario[rest], pilot_reps),
         sc$n_datasets[rest]), "pipe.txt")
  w(tier("S", sc$scenario[big], from(sc$scenario[big], pilot_reps), sc$n_datasets[big]),
    "pipe_dense.txt")
  w(tier("S", sc$scenario[bin], from(sc$scenario[bin], pilot_reps), sc$n_datasets[bin]),
    "pipe_bin.txt")
  w(tier("A", sa$scenario, from(sa$scenario, pilot_reps), sa$n_datasets), "single.txt")
  w(rbind(tier("C", cells$cell, from(cells$cell, pilot_draws), 200L),
          tier("C", cells$cell, rep(201L, nrow(cells)), n_sbc)), "sbc.txt")
}
