# Write the betaprior task files into hpc/betaprior-tasks/.
#
#   Rscript hpc/betaprior-tasks.R                                # blocks estimated
#   Rscript hpc/betaprior-tasks.R <timing dir> ... [done=<dir>]  # blocks from the pilot
#
# prep.txt fixes the SBC priors and draws the truths (route P), and must run
# before any SBC file. The pilot fits datasets 1-3 of every pipeline scenario
# and draws 1-10 of every SBC cell with their second runs: dataset 1 of each
# scenario (pilot_pipe1.txt) compiles its programs into the seed cache before
# datasets 2 and 3 (pilot_pipe2.txt), and pilot_sbc2.txt runs after
# pilot_sbc.txt. Production: pipe.txt (route S), sbc.txt (route C, first runs)
# and sbc2.txt (route D, second runs, after sbc.txt so that each records
# whether its data equal the first run's). Each name starts at its first
# dataset or draw not yet in done=<dir> (default ignore/betaprior).
#
# A block is the number of datasets or draws expected to take about an hour.
# Without a timing dir, the seconds per dataset or draw are estimates from the
# nearest cells fitted at the production commit, which blocks.csv names: the
# pipeline from the comparator at R15_r2_p70 and from the regularising
# variant of geo_r3_p70_log (hpc/priorset-tasks/blocks.csv), and the SBC runs
# from the regularising variants of geo_r3_p70_log, the first from
# priorset-tasks and the second from sbc2-tasks/blocks_priorset.csv. With
# timing dirs (the fetched pilot outputs: out/, sbc/out/ and sbc/second/), the
# seconds are the pilot means, without dataset 1 of a scenario, which
# compiles, and a block leaves a minute of its hour for compiling. pilot.csv
# gives the pilot files' expected task-hours, with a minute per equation for
# each line that compiles, and the time limit to submit them with.
for (f in c("R/simulate.R", "R/rules.R", "R/part2_average.R", "R/part3_sim.R",
            "R/part3_run.R", "R/part2_run.R", "R/part4_sim.R", "R/part4_sbc.R",
            "R/part5_sbc.R", "R/logaxis.R", "R/dense.R", "R/priorset.R", "R/sbc2.R",
            "R/families.R", "R/betaprior.R")) source(f)
args <- commandArgs(trailingOnly = TRUE)
design <- part2_read_design("data/part2/design.rds")
sc <- betaprior_scenarios(design)
cells <- betaprior_sbc_cells()
out <- "hpc/betaprior-tasks"
dir.create(out, showWarnings = FALSE)
w <- function(x, name) {
  utils::write.table(x, file.path(out, name), quote = FALSE, row.names = FALSE,
                     col.names = FALSE)
}
pilot_draws <- 10L
w(data.frame(route = "P", name = cells$cell, from = 0L, to = 0L), "prep.txt")
w(data.frame(route = "S", name = sc$scenario, from = 1L, to = 1L), "pilot_pipe1.txt")
w(data.frame(route = "S", name = rep(sc$scenario, each = 2), from = 2:3, to = 2:3),
  "pilot_pipe2.txt")
w(data.frame(route = "C", name = cells$cell, from = 1L, to = pilot_draws), "pilot_sbc.txt")
w(data.frame(route = "D", name = cells$cell, from = 1L, to = pilot_draws), "pilot_sbc2.txt")

done_dir <- "ignore/betaprior"
for (a in grep("^done=", args, value = TRUE)) done_dir <- sub("^done=", "", a)
timing_dirs <- grep("^done=", args, value = TRUE, invert = TRUE)
if (length(timing_dirs)) {
  read_dir <- function(dir, pattern, fun) {
    files <- list.files(dir, pattern, recursive = TRUE, full.names = TRUE)
    do.call(rbind, lapply(files, function(f) fun(readRDS(f))))
  }
  pipe <- do.call(rbind, lapply(timing_dirs, function(d) {
    read_dir(file.path(d, "out"), "^rep_[0-9]+\\.rds$", function(o) {
      data.frame(name = o$scenario, route = "S", i = o$rep,
                 seconds = o$timing$fit_s + o$timing$refit_s + o$timing$average_s)
    })
  }))
  sbc <- do.call(rbind, lapply(timing_dirs, function(d) {
    rbind(
      read_dir(file.path(d, "sbc", "out"), "^draw_[0-9]+\\.rds$", function(o) {
        data.frame(name = o$cell, route = "C", i = o$i, seconds = o$seconds)
      }),
      read_dir(file.path(d, "sbc", "second"), "^draw_[0-9]+\\.rds$", function(o) {
        data.frame(name = o$cell, route = "D", i = o$i, seconds = o$seconds)
      })
    )
  }))
  est <- rbind(stats::aggregate(seconds ~ name + route, pipe[pipe$i > 1, ], mean),
               stats::aggregate(seconds ~ name + route, sbc, mean))
  est$from <- "pilot"
  lacking <- setdiff(paste(c(rep("S", nrow(sc)), rep(c("C", "D"), each = nrow(cells))),
                           c(sc$scenario, cells$cell, cells$cell)),
                     paste(est$route, est$name))
  if (length(lacking)) stop("no pilot seconds for ", paste(lacking, collapse = ", "))
} else {
  pb <- utils::read.csv("hpc/priorset-tasks/blocks.csv", stringsAsFactors = FALSE)
  s2 <- utils::read.csv("hpc/sbc2-tasks/blocks_priorset.csv", stringsAsFactors = FALSE)
  near <- ifelse(sc$base_cell == "R15_r2_p70", sc$comparator,
                 paste0(sub("_.*", "", sc$scenario), "_geo_r3_p70_log_reg"))
  sbc_near <- paste0("geo_r3_p70_log_reg__", cells$equation)
  est <- rbind(
    data.frame(name = sc$scenario, route = "S", seconds = pb$seconds[match(near, pb$name)],
               from = paste0("estimate: ", near)),
    data.frame(name = cells$cell, route = "C", seconds = pb$seconds[match(sbc_near, pb$name)],
               from = paste0("estimate: ", sbc_near)),
    data.frame(name = cells$cell, route = "D",
               seconds = s2$seconds[match(sbc_near, s2$cell)],
               from = paste0("estimate: sbc2 ", sbc_near))
  )
  if (anyNA(est$seconds)) {
    stop("no estimate for ", paste(est$name[is.na(est$seconds)], collapse = ", "))
  }
}
cap <- c(S = 4L, C = 50L, D = 50L)
hour <- if (length(timing_dirs)) 3600 - 60 else 3600
est$block <- pmin(cap[est$route], pmax(ifelse(est$route == "S", 1L, 2L),
                                       as.integer(floor(hour / est$seconds))))
est <- est[order(est$route, est$name), c("name", "route", "seconds", "block", "from")]
utils::write.csv(est, file.path(out, "blocks.csv"), row.names = FALSE)
print(est, row.names = FALSE)

# Expected size of each pilot file: the estimate of each line, plus a minute
# per equation where a line compiles (dataset 1, and the first SBC draws).
sec_of <- function(route, name) est$seconds[match(paste(route, name), paste(est$route, est$name))]
n_decline <- length(bayesnec::models()$decline)
pilot <- do.call(rbind, lapply(c("pilot_pipe1.txt", "pilot_pipe2.txt", "pilot_sbc.txt",
                                 "pilot_sbc2.txt"), function(file) {
  t <- utils::read.table(file.path(out, file), col.names = c("route", "name", "from", "to"),
                         stringsAsFactors = FALSE)
  n_eq <- ifelse(t$route == "S", n_decline, 1L)
  compile <- ifelse(t$route == "S" & t$from > 1, 0, 60 * n_eq)
  sec <- (t$to - t$from + 1) * sec_of(t$route, t$name) + compile
  limit <- max(60, 30 * ceiling(2 * max(sec) / 60 / 30))
  data.frame(file = file, tasks = nrow(t), units = sum(t$to - t$from + 1),
             task_hours = round(sum(sec) / 3600, 1), max_task_min = round(max(sec) / 60),
             time_limit = sprintf("%d:%02d:00", limit %/% 60, limit %% 60), cpus = 4L,
             stringsAsFactors = FALSE)
}))
utils::write.csv(pilot, file.path(out, "pilot.csv"), row.names = FALSE)
print(pilot, row.names = FALSE)
cat("pilot task-hours:", sum(pilot$task_hours), "\n")

blk <- stats::setNames(est$block, paste(est$route, est$name))
list_done <- function(sub, pattern) {
  f <- list.files(file.path(done_dir, sub), pattern, recursive = TRUE)
  data.frame(name = basename(dirname(f)),
             i = as.integer(sub("^(rep|draw)_([0-9]+)\\.rds$", "\\2", basename(f))))
}
done <- list(S = list_done("out", "^rep_[0-9]+\\.rds$"),
             C = list_done(file.path("sbc", "out"), "^draw_[0-9]+\\.rds$"),
             D = list_done(file.path("sbc", "second"), "^draw_[0-9]+\\.rds$"))
# Blocks of each name from its first dataset or draw not yet done to `to`,
# cycled across names by block number.
tier <- function(route, names, to) {
  d <- done[[route]]
  do.call(rbind, lapply(seq_along(names), function(k) {
    from <- min(setdiff(seq_len(1000L), d$i[d$name == names[k]]))
    if (from > to) return(NULL)
    b <- blk[[paste(route, names[k])]]
    st <- seq(from, to, by = b)
    data.frame(route = route, name = names[k], from = st, to = pmin(st + b - 1L, to),
               pos = seq_along(st), k = k)
  })) |> (\(d) d[order(d$pos, d$k), c("route", "name", "from", "to")])()
}
prod <- list(pipe.txt = tier("S", sc$scenario, 50L),
             sbc.txt = tier("C", cells$cell, betaprior_n_draws),
             sbc2.txt = tier("D", cells$cell, betaprior_n_draws))
for (f in names(prod)) w(prod[[f]], f)
size <- vapply(prod, function(t) {
  sum((t$to - t$from + 1) * sec_of(t$route, t$name)) / 3600
}, numeric(1))
print(round(size, 1))
cat("production task-hours:", round(sum(size), 1), "\n")
