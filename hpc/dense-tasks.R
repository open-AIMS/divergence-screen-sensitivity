# Write the dense-design task files into hpc/dense-tasks/.
#
#   Rscript hpc/dense-tasks.R               # prep and the pilot files
#   Rscript hpc/dense-tasks.R <timing dir> ... [done=<dir>]
#                                           # also blocks.csv, pipe.txt,
#                                           # single.txt, single_d1r3.txt, sbc.txt,
#                                           # fine_first.txt and fine.txt
#
# The pilot fitted datasets 1-5 of every model-average (S) and single-equation
# (A) scenario and draws 1-20 of every SBC cell: dataset 1 of each
# model-average scenario (pilot_pipe1.txt) compiled its programs into the seed
# cache before datasets 2-5 (pilot_pipe2.txt), and each single-equation
# scenario ran datasets 1-5 in one task (pilot_single.txt). pilot_fine1.txt and
# pilot_fine2.txt piloted the fine design at ratio 1.164. Those pilots were
# made at bd160b83 or at a replaced ratio and are set aside; their fetched
# outputs (out/<scenario>/rep_NNN.rds and sbc/out/<cell>/draw_NNN.rds), in the
# timing dirs, give seconds per dataset or draw only. A production block is the
# number of datasets or draws expected to take about an hour, from those mean
# seconds without dataset 1, which compiles. Each name starts at its first
# dataset or draw not yet in done=<dir> (default ignore/dense, the fetched
# production outputs). prep.txt fixes the SBC priors and must run before
# sbc.txt; SBC draws up to 200 of every cell come before 201-500.
# fine_first.txt holds the first two datasets of each fine scenario, to be run
# and checked before fine.txt. pilot_d1r3.txt pilots the single-equation
# comparator D1_r3 (datasets 1-2 of each scenario, writing to the seed cache)
# and single_d1r3.txt covers it in production.
for (f in c("R/simulate.R", "R/rules.R", "R/part3_sim.R", "R/part4_sim.R",
            "R/part4_sbc.R", "R/part5_sbc.R", "R/logaxis.R", "R/dense.R")) source(f)
args <- commandArgs(trailingOnly = TRUE)
design <- part2_read_design("data/part2/design.rds")
sc <- dense_scenarios(design)
sa <- dense_a_scenarios(design)
sf <- fine_scenarios(design)
sd <- d1r3_scenarios(design)
cells <- dense_sbc_cells()
out <- "hpc/dense-tasks"
dir.create(out, showWarnings = FALSE)
w <- function(x, name) {
  utils::write.table(x, file.path(out, name), quote = FALSE, row.names = FALSE,
                     col.names = FALSE)
}
pilot_reps <- 5L
pilot_draws <- 20L
pilot_fine <- 3L
n_pipe <- 50L
n_a <- 100L
n_sbc <- 500L
w(data.frame(route = "P", name = cells$cell, from = 0L, to = 0L), "prep.txt")
w(data.frame(route = "S", name = sc$scenario, from = 1L, to = 1L), "pilot_pipe1.txt")
w(data.frame(route = "S", name = rep(sc$scenario, each = pilot_reps - 1L),
             from = 2:pilot_reps, to = 2:pilot_reps), "pilot_pipe2.txt")
w(data.frame(route = "A", name = sa$scenario, from = 1L, to = pilot_reps),
  "pilot_single.txt")
w(data.frame(route = "C", name = cells$cell, from = 1L, to = pilot_draws), "pilot_sbc.txt")
w(data.frame(route = "S", name = sf$scenario, from = 1L, to = 1L), "pilot_fine1.txt")
w(data.frame(route = "S", name = rep(sf$scenario, each = pilot_fine - 1L),
             from = 2:pilot_fine, to = 2:pilot_fine), "pilot_fine2.txt")
w(data.frame(route = "A", name = sd$scenario, from = 1L, to = 2L), "pilot_d1r3.txt")

if (length(args)) {
  done_dir <- "ignore/dense"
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
  tier <- function(route, names, from, to, size = blk[names]) {
    do.call(rbind, lapply(seq_along(names), function(k) {
      if (from[k] > to) return(NULL)
      st <- seq(from[k], to, by = size[[k]])
      data.frame(route = route, name = names[k], from = st,
                 to = pmin(st + size[[k]] - 1L, to), pos = seq_along(st), k = k)
    })) |> (\(d) d[order(d$pos, d$k), c("route", "name", "from", "to")])()
  }
  w(tier("S", sc$scenario, from(sc$scenario), n_pipe), "pipe.txt")
  w(tier("A", sa$scenario, from(sa$scenario), n_a), "single.txt")
  w(tier("A", sd$scenario, from(sd$scenario), n_a), "single_d1r3.txt")
  w(rbind(tier("C", cells$cell, from(cells$cell), 200L),
          tier("C", cells$cell, from(cells$cell, 201L), n_sbc)), "sbc.txt")
  w(tier("S", sf$scenario, from(sf$scenario), 2L, size = rep(2L, nrow(sf))),
    "fine_first.txt")
  w(tier("S", sf$scenario, from(sf$scenario, 3L), n_pipe), "fine.txt")
}
