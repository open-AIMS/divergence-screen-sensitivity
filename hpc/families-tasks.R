# Write the families task files into hpc/families-tasks/.
#
#   Rscript hpc/families-tasks.R                              # every file, blocks
#                                                             # estimated
#   Rscript hpc/families-tasks.R <timing dir> ... [done=<dir>]  # blocks from the pilot
#
# prep.txt fixes the SBC priors (route P) and must run before any SBC file.
# The pilot fits datasets 1-3 of every pipeline scenario and draws 1-10 of
# every SBC cell with their second runs: dataset 1 of each scenario
# (pilot_pipe1.txt, pilot_all1.txt) compiles its programs into the seed cache
# before datasets 2 and 3 (pilot_pipe2.txt, pilot_all2.txt), and
# pilot_sbc2.txt runs after pilot_sbc.txt. The `all` set is in files of its own
# (pilot_all*.txt, pipe_all.txt), because it fits 24 equations and takes the
# most memory. Production: pipe.txt and pipe_all.txt (route S), sbc.txt
# (route C, first runs) and sbc2.txt (route D, second runs, after sbc.txt so
# that each records whether its data equal the first run's).
#
# A block is the number of datasets or draws expected to take about an hour.
# Without a timing dir, the seconds per dataset or draw are estimates from
# the nearest existing cells, which blocks.csv names: the negative binomial
# scenarios from the Gamma cells of geo_r3_p70_log, the beta-binomial ones from
# the binomial cells, the `all` set from its decline cell times 24 / 15
# equations (priorset-tasks/blocks.csv), and the SBC runs from the
# regularising variants of geo_r3_p70_log, the first from priorset-tasks and
# the second from sbc2-tasks/blocks_priorset.csv. pilot.csv gives the pilot
# files' expected task-hours from the same estimates, with an allowance for
# compiling, and their memory from the production file each pilots
# (requests.csv). Pilot files are not in requests.csv, so a pilot is
# submitted with `hpc/part3-hpc.sh array`, with its time limit as the <time>
# argument and its memory as `-- --mem=<memory_gb>G`. With timing dirs (the
# fetched pilot outputs: out/, sbc/out/ and sbc/second/), the seconds are the
# pilot means, without dataset 1 of a scenario, which compiles, and a block
# leaves a minute of its hour for a task that compiles its program. Each name
# starts at its first dataset or draw not yet in done=<dir> (default
# ignore/families).
for (f in c("R/simulate.R", "R/rules.R", "R/part2_average.R", "R/part3_sim.R",
            "R/part3_run.R", "R/part2_run.R", "R/part4_sim.R", "R/part4_sbc.R",
            "R/part5_sbc.R", "R/logaxis.R", "R/dense.R", "R/priorset.R", "R/sbc2.R",
            "R/families.R")) source(f)
args <- commandArgs(trailingOnly = TRUE)
design <- part2_read_design("data/part2/design.rds")
sc <- families_scenarios(design)
# hpc/families-nb900-tasks.R writes the low-noise cell's files.
sc <- sc[!grepl(paste0("_", families_nb_low$tag, "_"), sc$scenario, fixed = TRUE), ]
cells <- families_sbc_cells()
out <- "hpc/families-tasks"
dir.create(out, showWarnings = FALSE)
w <- function(x, name) {
  utils::write.table(x, file.path(out, name), quote = FALSE, row.names = FALSE,
                     col.names = FALSE)
}
pilot_draws <- 10L
is_all <- sc$model_set == "all"
fam <- sc$scenario[!is_all]
all <- sc$scenario[is_all]
w(data.frame(route = "P", name = cells$cell, from = 0L, to = 0L), "prep.txt")
w(data.frame(route = "S", name = fam, from = 1L, to = 1L), "pilot_pipe1.txt")
w(data.frame(route = "S", name = rep(fam, each = 2), from = 2:3, to = 2:3), "pilot_pipe2.txt")
w(data.frame(route = "S", name = all, from = 1L, to = 1L), "pilot_all1.txt")
w(data.frame(route = "S", name = rep(all, each = 2), from = 2:3, to = 2:3), "pilot_all2.txt")
w(data.frame(route = "C", name = cells$cell, from = 1L, to = pilot_draws), "pilot_sbc.txt")
w(data.frame(route = "D", name = cells$cell, from = 1L, to = pilot_draws), "pilot_sbc2.txt")

done_dir <- "ignore/families"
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
  lacking <- setdiff(c(sc$scenario, cells$cell), est$name)
  if (length(lacking)) stop("no pilot seconds for ", paste(lacking, collapse = ", "))
} else {
  pb <- utils::read.csv("hpc/priorset-tasks/blocks.csv", stringsAsFactors = FALSE)
  s2 <- utils::read.csv("hpc/sbc2-tasks/blocks_priorset.csv", stringsAsFactors = FALSE)
  n_eq <- vapply(bayesnec::models()[c("decline", "all")], length, integer(1))
  near <- function(s) {
    t <- sub("_.*", "", s)
    if (grepl("_nb_log_", s)) return(c(paste0(t, "_geo_r3_p70_gam_log_reg"), 1))
    if (grepl("_bb_log_", s)) return(c(paste0(t, "_geo_r3_p70_bin_log_reg"), 1))
    base <- if (grepl("_R15_", s)) "_R15_r2_p70_uninf" else "_geo_r3_p70_log_reg"
    c(paste0(t, base), n_eq[["all"]] / n_eq[["decline"]])
  }
  nr <- t(vapply(sc$scenario, near, character(2)))
  s_sec <- pb$seconds[match(nr[, 1], pb$name)] * as.numeric(nr[, 2])
  c_from <- paste0("geo_r3_p70_log_reg__", cells$equation)
  d_from <- paste0("geo_r3_p70_log_reg__", cells$equation)
  est <- rbind(
    data.frame(name = sc$scenario, route = "S", seconds = s_sec,
               from = paste0("estimate: ", nr[, 1],
                             ifelse(nr[, 2] == "1", "", paste0(" x ", n_eq[["all"]], "/",
                                                               n_eq[["decline"]])))),
    data.frame(name = cells$cell, route = "C", seconds = pb$seconds[match(c_from, pb$name)],
               from = paste0("estimate: ", c_from)),
    data.frame(name = cells$cell, route = "D", seconds = s2$seconds[match(d_from, s2$cell)],
               from = paste0("estimate: sbc2 ", d_from))
  )
  if (anyNA(est$seconds)) stop("no estimate for ", paste(est$name[is.na(est$seconds)],
                                                       collapse = ", "))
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
pilot <- do.call(rbind, lapply(c("pilot_pipe1.txt", "pilot_pipe2.txt", "pilot_all1.txt",
                                 "pilot_all2.txt", "pilot_sbc.txt", "pilot_sbc2.txt"),
                               function(file) {
  t <- utils::read.table(file.path(out, file), col.names = c("route", "name", "from", "to"),
                         stringsAsFactors = FALSE)
  n_eq <- ifelse(t$route != "S", 1L, ifelse(t$name %in% all, 24L, 13L))
  compile <- ifelse(t$route == "S" & t$from > 1, 0, 60 * n_eq)
  sec <- (t$to - t$from + 1) * sec_of(t$route, t$name) + compile
  limit <- max(60, 30 * ceiling(2 * max(sec) / 60 / 30))
  data.frame(file = file, tasks = nrow(t), units = sum(t$to - t$from + 1),
             task_hours = round(sum(sec) / 3600, 1), max_task_min = round(max(sec) / 60),
             time_limit = sprintf("%d:%02d:00", limit %/% 60, limit %% 60), cpus = 4L,
             stringsAsFactors = FALSE)
}))
req_path <- file.path(out, "requests.csv")
req <- if (file.exists(req_path)) utils::read.csv(req_path, stringsAsFactors = FALSE)
pilots_of <- c(pilot_pipe1.txt = "pipe.txt", pilot_pipe2.txt = "pipe.txt",
               pilot_all1.txt = "pipe_all.txt", pilot_all2.txt = "pipe_all.txt",
               pilot_sbc.txt = "sbc.txt", pilot_sbc2.txt = "sbc2.txt")
k <- if (is.null(req)) NA_integer_ else match(pilots_of[pilot$file], req$file)
if (anyNA(k)) message("no requests.csv row for some pilot files; run hpc/requests.R")
pilot$memory_gb <- if (is.null(req)) NA else req$memory_gb[k]
pilot$peak_gib <- if (is.null(req)) NA else req$pilot_peak_gib[k]
pilot$peak_from <- if (is.null(req)) NA else req$pilot_jobs[k]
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
w(tier("S", fam, families_n_datasets), "pipe.txt")
w(tier("S", all, families_n_datasets), "pipe_all.txt")
w(tier("C", cells$cell, families_n_draws), "sbc.txt")
w(tier("D", cells$cell, families_n_draws), "sbc2.txt")
