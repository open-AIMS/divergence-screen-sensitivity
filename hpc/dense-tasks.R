# Write the dense-design task files into hpc/dense-tasks/.
#
#   Rscript hpc/dense-tasks.R               # prep and the pilot files
#   Rscript hpc/dense-tasks.R <pilot dir> [<fine timing dir>]
#                                           # also blocks.csv, pipe.txt,
#                                           # single.txt, sbc.txt and fine.txt
#
# The pilot fits datasets 1-5 of every model-average (S) and single-equation
# (A) scenario and draws 1-20 of every SBC cell, and is kept. Dataset 1 of
# each model-average scenario (pilot_pipe1.txt) compiles its programs into the
# seed cache before datasets 2-5 (pilot_pipe2.txt) run; a single-equation
# scenario runs datasets 1-5 in one task (pilot_single.txt), which also writes
# to the seed cache. The pilot dir holds its fetched
# outputs (out/<scenario>/rep_NNN.rds and sbc/out/<cell>/draw_NNN.rds). A
# production block is the number of datasets or draws expected to take about
# an hour, from the pilot's mean seconds without dataset 1, which compiles.
# SBC draws 21-200 of every cell come before 201-500. pilot_fine1.txt and
# pilot_fine2.txt piloted the fine design at ratio 1.164, which was then
# replaced; those outputs, in <fine timing dir>, give its seconds per dataset
# only. fine.txt covers datasets 1-50 of each fine scenario, with a first
# block of two datasets so that an early failure shows quickly.
for (f in c("R/simulate.R", "R/rules.R", "R/part3_sim.R", "R/part4_sim.R",
            "R/part4_sbc.R", "R/part5_sbc.R", "R/logaxis.R", "R/dense.R")) source(f)
args <- commandArgs(trailingOnly = TRUE)
design <- part2_read_design("data/part2/design.rds")
sc <- dense_scenarios(design)
sa <- dense_a_scenarios(design)
sf <- fine_scenarios(design)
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

if (length(args)) {
  read_dir <- function(dir, pattern, fun) {
    files <- list.files(dir, pattern, recursive = TRUE, full.names = TRUE)
    do.call(rbind, lapply(files, function(f) fun(readRDS(f))))
  }
  pipe_dir <- function(dir) {
    read_dir(file.path(dir, "out"), "^rep_[0-9]+\\.rds$", function(o) {
      s <- if (identical(o$arm, "A")) {
        sum(o$timing$elapsed_s) + o$timing$score_s[1]
      } else {
        o$timing$fit_s + o$timing$refit_s + o$timing$average_s
      }
      data.frame(name = o$scenario, route = if (identical(o$arm, "A")) "A" else "S",
                 i = o$rep, seconds = s)
    })
  }
  pipe <- pipe_dir(args[1])
  timing <- rbind(pipe, if (length(args) >= 2) pipe_dir(args[2]))
  sbc <- read_dir(file.path(args[1], "sbc", "out"), "^draw_[0-9]+\\.rds$", function(o) {
    data.frame(name = o$cell, route = "C", i = o$i, seconds = o$seconds)
  })
  est <- rbind(stats::aggregate(seconds ~ name + route, timing[timing$i > 1, ], mean),
               stats::aggregate(seconds ~ name + route, sbc, mean))
  cap <- c(S = 4L, A = 25L, C = 50L)
  est$block <- pmin(cap[est$route], pmax(ifelse(est$route == "C", 2L, 1L),
                                         as.integer(floor(3600 / est$seconds))))
  utils::write.csv(est, file.path(out, "blocks.csv"), row.names = FALSE)
  print(est)
  blk <- stats::setNames(est$block, est$name)
  # A pilot task cut short by its time limit leaves part of its range undone;
  # each name starts at its first dataset or draw the pilot did not write.
  done <- rbind(pipe[, c("name", "i")], sbc[, c("name", "i")])
  first_missing <- function(name, upto) {
    min(setdiff(seq_len(upto + 1L), done$i[done$name == name]))
  }
  # Blocks of from:to of each name, cycled across names by block number.
  tier <- function(route, names, from, to) {
    do.call(rbind, lapply(seq_along(names), function(k) {
      if (from[k] > to) return(NULL)
      st <- seq(from[k], to, by = blk[[names[k]]])
      data.frame(route = route, name = names[k], from = st,
                 to = pmin(st + blk[[names[k]]] - 1L, to), pos = seq_along(st), k = k)
    })) |> (\(d) d[order(d$pos, d$k), c("route", "name", "from", "to")])()
  }
  from <- function(names, upto) vapply(names, first_missing, integer(1), upto = upto)
  w(tier("S", sc$scenario, from(sc$scenario, pilot_reps), n_pipe), "pipe.txt")
  w(tier("A", sa$scenario, from(sa$scenario, pilot_reps), n_a), "single.txt")
  w(rbind(tier("C", cells$cell, from(cells$cell, pilot_draws), 200L),
          tier("C", cells$cell, rep(201L, nrow(cells)), n_sbc)), "sbc.txt")
  fine <- do.call(rbind, lapply(seq_along(sf$scenario), function(k) {
    b <- blk[[sf$scenario[k]]]
    st <- c(1L, seq(3L, n_pipe, by = b))
    data.frame(route = "S", name = sf$scenario[k], from = st,
               to = pmin(c(2L, st[-1] + b - 1L), n_pipe), pos = seq_along(st), k = k)
  }))
  w(fine[order(fine$pos, fine$k), c("route", "name", "from", "to")], "fine.txt")
}
