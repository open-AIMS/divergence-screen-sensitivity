# Write the prior-set task files into hpc/priorset-tasks/.
#
#   Rscript hpc/priorset-tasks.R                              # prep and pilot files
#   Rscript hpc/priorset-tasks.R <timing dir> ... [done=<dir>]  # also blocks.csv and
#                                                             # the production files
#
# The pilot fitted datasets 1-2 of every model-average (S) and single-equation
# (A) variant and draws 1-20 of every SBC variant: dataset 1 of a
# model-average variant (pilot_pipe1*.txt) compiled its programs into the seed
# cache before dataset 2 (pilot_pipe2*.txt), and a single-equation variant ran
# datasets 1-2 in one task (pilot_single.txt). It was made at bd160b83 and is
# set aside; its fetched outputs (out/<scenario>/rep_NNN.rds and
# sbc/out/<cell>/draw_NNN.rds), in the timing dirs, give seconds per dataset or
# draw only. Binomial variants are in files of their own (*_bin.txt), and so
# are the dense and fine variants (pipe_dense.txt), which take the most
# memory. A production block is the number of datasets or draws expected to
# take about an hour, from those mean seconds without dataset 1, which
# compiles. Each name starts at its first dataset or draw not yet in
# done=<dir> (default ignore/priorset, the fetched production outputs).
# prep.txt fixes the SBC priors and must run before sbc.txt; SBC draws up to
# 200 of every cell come before 201-500.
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
  done_dir <- "ignore/priorset"
  for (a in grep("^done=", args, value = TRUE)) done_dir <- sub("^done=", "", a)
  timing_dirs <- grep("^done=", args, value = TRUE, invert = TRUE)
  read_dir <- function(dir, pattern, fun) {
    files <- list.files(dir, pattern, recursive = TRUE, full.names = TRUE)
    do.call(rbind, lapply(files, function(f) fun(readRDS(f))))
  }
  pipe <- do.call(rbind, lapply(timing_dirs, function(d) {
    read_dir(file.path(d, "out"), "^rep_[0-9]+\\.rds$", function(o) {
      s <- if (identical(o$arm, "A")) {
        sum(o$timing$elapsed_s) + o$timing$score_s[1]
      } else {
        o$timing$fit_s + o$timing$refit_s + o$timing$average_s
      }
      data.frame(name = o$scenario, route = if (identical(o$arm, "A")) "A" else "S",
                 i = o$rep, seconds = s)
    })
  }))
  sbc <- do.call(rbind, lapply(timing_dirs, function(d) {
    read_dir(file.path(d, "sbc", "out"), "^draw_[0-9]+\\.rds$", function(o) {
      data.frame(name = o$cell, route = "C", i = o$i, seconds = o$seconds)
    })
  }))
  est <- rbind(stats::aggregate(seconds ~ name + route, pipe[pipe$i > 1, ], mean),
               stats::aggregate(seconds ~ name + route, sbc, mean))
  cap <- c(S = 4L, A = 25L, C = 50L)
  est$block <- pmin(cap[est$route], pmax(ifelse(est$route == "C", 2L, 1L),
                                         as.integer(floor(3600 / est$seconds))))
  utils::write.csv(est, file.path(out, "blocks.csv"), row.names = FALSE)
  print(est)
  blk <- stats::setNames(est$block, est$name)
  done <- c(list.files(file.path(done_dir, "out"), "^rep_[0-9]+\\.rds$", recursive = TRUE),
            list.files(file.path(done_dir, "sbc", "out"), "^draw_[0-9]+\\.rds$",
                       recursive = TRUE))
  done_name <- basename(dirname(done))
  done_i <- as.integer(sub("^(rep|draw)_([0-9]+)\\.rds$", "\\2", basename(done)))
  from <- function(names, lo = 1L) {
    vapply(names, function(nm) {
      max(lo, min(setdiff(seq_len(1000L), done_i[done_name == nm])))
    }, integer(1))
  }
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
  w(tier("S", sc$scenario[rest], from(sc$scenario[rest]), sc$n_datasets[rest]), "pipe.txt")
  w(tier("S", sc$scenario[big], from(sc$scenario[big]), sc$n_datasets[big]),
    "pipe_dense.txt")
  w(tier("S", sc$scenario[bin], from(sc$scenario[bin]), sc$n_datasets[bin]),
    "pipe_bin.txt")
  w(tier("A", sa$scenario, from(sa$scenario), sa$n_datasets), "single.txt")
  w(rbind(tier("C", cells$cell, from(cells$cell), 200L),
          tier("C", cells$cell, from(cells$cell, 201L), n_sbc)), "sbc.txt")
}
