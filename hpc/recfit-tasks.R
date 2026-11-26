# Write the recfit task files into hpc/recfit-tasks/ (plan section 11).
#
#   Rscript hpc/recfit-tasks.R                # the pilot files
#   Rscript hpc/recfit-tasks.R <timing dir>   # also blocks.csv and the production files
#
# check.txt: the sample check, one stored dataset per line, of four cells that
# cover both prior sets, Part 2's arm B, Part 4 and the log-axis refit, and
# datasets where ecxll5 did and did not fit at bd160b83. pilot_pipe.txt: two
# datasets of five stored scenarios; pilot_prep.txt and pilot_sbc.txt: the
# prior files of the three refitted SBC cells and draws 1-5 of each;
# pilot_edge.txt: the stored dataset with no refit set.
# The production files cover every dataset or draw from 1, in blocks expected
# to take about an hour, from the mean seconds in the timing dir (fetched with
# `PART_DIR=recfit hpc/part3-hpc.sh fetch`): pipe.txt the stored scenarios that
# enter the manuscript, the four the stacking check reads first,
# pipe_superseded.txt the concentration-axis cells the
# log-axis refit replaced, prep.txt the prior files and sbc.txt the SBC draws.
# Outputs made by the pilot at the production commit are skipped.
for (f in c("R/simulate.R", "R/rules.R", "R/part3_sim.R", "R/part4_sim.R",
            "R/part4_sbc.R", "R/part5_sbc.R", "R/logaxis.R", "R/dense.R",
            "R/priorset.R", "R/sbc2.R", "R/stacking.R", "R/guard.R", "R/recfit.R")) {
  source(f)
}
args <- commandArgs(trailingOnly = TRUE)
design <- part2_read_design("data/part2/design.rds")
sc <- recfit_scenarios(design)
cells <- recfit_sbc_cells(design)
out <- "hpc/recfit-tasks"
dir.create(out, showWarnings = FALSE)
w <- function(x, name) {
  utils::write.table(x[, c("route", "name", "from", "to")], file.path(out, name),
                     quote = FALSE, row.names = FALSE, col.names = FALSE)
}
one <- function(route, name, i) data.frame(route = route, name = name, from = i, to = i)

# ecxll5 failed to initialise at bd160b83 in datasets 4 and 12 of T2_gamlog_r3_p70
# and 2 of T1_geo_r3_p70_log, and fitted in the others.
check <- rbind(one("K", "B_T1", 1:3), one("K", "T1_geo_r3_p70_log", 1:3),
               one("K", "T2_gamlog_r3_p70", c(1L, 4L, 12L)),
               one("K", "T2_geo_r3_p70_bin_log", 1:3))
w(check, "check.txt")
pilot <- c("B_T2", "T1_R15_r3_p70", "T1_gamlog_r3_p70", "T1_geo_r3_p70_bin_log",
           "T2_geo_r3_p70_log")
w(data.frame(route = "S", name = pilot, from = 1L, to = 2L), "pilot_pipe.txt")
w(data.frame(route = "P", name = cells$cell, from = 0L, to = 0L), "pilot_prep.txt")
w(data.frame(route = "C", name = cells$cell, from = 1L, to = 5L), "pilot_sbc.txt")
# The one stored dataset whose refit route refitted nothing (ecxll5 failed and
# every other equation passed), so its refit route is the primary set.
edge <- data.frame(route = "S", name = "T2_geo_r2_p70_log", from = 14L, to = 14L)
w(edge, "pilot_edge.txt")

if (length(args)) {
  files <- list.files(file.path(args[1], "out"), "^rep_[0-9]+\\.rds$", recursive = TRUE,
                      full.names = TRUE)
  pipe <- do.call(rbind, lapply(files, function(f) {
    o <- readRDS(f)
    data.frame(name = o$scenario, rep = o$rep,
               seconds = o$timing$fit_s + o$timing$average_s)
  }))
  # Leave out the edge dataset: it assembles one route, not two, so it runs
  # about twice as fast as any other dataset.
  pipe <- pipe[!(pipe$name %in% edge$name & pipe$rep >= edge$from & pipe$rep <= edge$to), ]
  sfiles <- list.files(file.path(args[1], "sbc"), "^draw_[0-9]+\\.rds$", recursive = TRUE,
                       full.names = TRUE)
  sbc <- do.call(rbind, lapply(sfiles, function(f) {
    o <- readRDS(f)
    data.frame(name = o$cell, i = o$i, seconds = o$seconds)
  }))
  # Seconds per dataset by family and axis, since the pilot covered five scenarios,
  # or by family where the pilot did not fit that axis; the first dataset of a task
  # also compiles the scenario's ecxll5 program.
  kind <- function(s) {
    r <- sc[match(s, sc$scenario), ]
    paste(r$family, ifelse(r$x_fit == "log1p", "log1p", "conc"))
  }
  family_of <- function(s) sc$family[match(s, sc$scenario)]
  pipe$kind <- kind(pipe$name)
  pipe$family <- family_of(pipe$name)
  per_kind <- stats::aggregate(seconds ~ kind, pipe, mean)
  per_family <- stats::aggregate(seconds ~ family, pipe, mean)
  pipe_s <- per_kind$seconds[match(kind(sc$scenario), per_kind$kind)]
  pipe_s[is.na(pipe_s)] <- per_family$seconds[match(family_of(sc$scenario[is.na(pipe_s)]),
                                                    per_family$family)]
  per_draw <- stats::aggregate(seconds ~ name, sbc, sum)
  per_draw$seconds <- per_draw$seconds / stats::aggregate(i ~ name, unique(sbc[, 1:2]),
                                                          length)$i
  est <- rbind(
    data.frame(name = sc$scenario, seconds = pipe_s),
    per_draw
  )
  if (anyNA(est$seconds)) {
    stop("no pilot timing for ", paste(est$name[is.na(est$seconds)], collapse = ", "))
  }
  est$block <- pmin(25L, pmax(1L, as.integer(floor(3600 / est$seconds))))
  utils::write.csv(est, file.path(out, "blocks.csv"), row.names = FALSE)
  print(est)
  blk <- stats::setNames(est$block, est$name)
  lines <- function(route, names, n) {
    x <- do.call(rbind, lapply(seq_along(names), function(k) {
      st <- seq(1L, n[k], by = blk[[names[k]]])
      data.frame(route = route, name = names[k], from = st,
                 to = pmin(st + blk[[names[k]]] - 1L, n[k]), pos = seq_along(st), k = k)
    }))
    x[order(x$pos, x$k), ]
  }
  # The stacking check reads the refits of its four scenarios, so they go first.
  keep <- !sc$superseded
  first <- sc$scenario %in% stacking_scenarios()$scenario
  w(rbind(lines("S", sc$scenario[keep & first], sc$n_datasets[keep & first]),
          lines("S", sc$scenario[keep & !first], sc$n_datasets[keep & !first])),
    "pipe.txt")
  w(lines("S", sc$scenario[!keep], sc$n_datasets[!keep]), "pipe_superseded.txt")
  w(data.frame(route = "P", name = cells$cell, from = 0L, to = 0L), "prep.txt")
  w(lines("C", cells$cell, cells$n_draws), "sbc.txt")
}
