# Write the Part 5 task files into hpc/part5-tasks/.
#
#   Rscript hpc/part5-tasks.R                 # prep.txt and pilot.txt
#   Rscript hpc/part5-tasks.R <pilot dir>     # also blocks.csv and sbc.txt
#
# The pilot dir holds the fetched pilot draws (sbc/out/<cell>/draw_NNN.rds).
# Seconds per draw come from the pilot for the binomial cells and from Part 4
# (data/part4/part4_tables.rds), scaled by the pilot's NSEC overhead, for the
# NSEC cells. A block is the number of draws expected to take about an hour.
#
# sbc.txt runs in three tiers, each cycling through its cells block by block:
# 1. log1p cells at 15 trials (draws 1-300) and the NSEC cells at R15_r2_p70
#    and geo_r3_p70 (draws 1-200);
# 2. concentration-scale cells at 15 trials and the NSEC cells at
#    geo_r3_full (1-150 and 1-200), then the 60-trial cells (1-150);
# 3. draws 151-300 of the concentration-scale 15-trial cells, then of the
#    60-trial cells.
for (f in c("R/simulate.R", "R/rules.R", "R/part3_sim.R", "R/part4_sim.R",
            "R/part4_sbc.R", "R/part5_sbc.R")) source(f)
args <- commandArgs(trailingOnly = TRUE)
cells <- part5_cells()
bin <- cells[cells$family == "binomial", ]
nsec <- cells[cells$family == "gaussian", ]
out <- "hpc/part5-tasks"
dir.create(out, showWarnings = FALSE)
w <- function(x, name) {
  utils::write.table(x, file.path(out, name), quote = FALSE, row.names = FALSE,
                     col.names = FALSE)
}
pilot_nsec <- c("R15_r2_p70__ecxwb1", "geo_r3_p70__ecx4param",
                "geo_r3_full__nec4param")
w(data.frame(route = "P", name = bin$cell, from = 0L, to = 0L), "prep.txt")
w(rbind(data.frame(route = "C", name = bin$cell, from = 1L, to = 3L),
        data.frame(route = "C", name = pilot_nsec, from = 1L, to = 2L)),
  "pilot.txt")

if (length(args)) {
  secs <- function(dir) {
    files <- list.files(dir, "^draw_[0-9]+\\.rds$", recursive = TRUE,
                        full.names = TRUE)
    do.call(rbind, lapply(files, function(f) {
      o <- readRDS(f)
      data.frame(cell = o$cell, i = o$i, seconds = o$seconds)
    }))
  }
  pilot <- secs(file.path(args[1], "sbc", "out"))
  p4 <- readRDS("data/part4/part4_tables.rds")$sbc_draws
  # The NSEC overhead: the pilot's seconds against Part 4's for the same draws.
  same <- merge(pilot, p4[, c("cell", "i", "seconds")], by = c("cell", "i"),
                suffixes = c("", "_p4"))
  overhead <- if (nrow(same)) sum(same$seconds) / sum(same$seconds_p4) else 1.2
  est <- rbind(
    stats::aggregate(seconds ~ cell, pilot[pilot$cell %in% bin$cell, ], mean),
    stats::aggregate(seconds ~ cell, p4[p4$cell %in% nsec$cell & p4$i <= 200, ],
                     mean) |> transform(seconds = seconds * overhead)
  )
  est$block <- pmin(50L, pmax(2L, as.integer(floor(3600 / est$seconds))))
  utils::write.csv(est, file.path(out, "blocks.csv"), row.names = FALSE)
  cat("NSEC overhead", round(overhead, 2), "\n")
  print(est)
  blk <- stats::setNames(est$block, est$cell)
  # Blocks of draws from:to of each cell, cycled across cells by block number.
  tier <- function(names, from, to) {
    do.call(rbind, lapply(seq_along(names), function(k) {
      st <- seq(from, to, by = blk[[names[k]]])
      data.frame(route = "C", name = names[k], from = st,
                 to = pmin(st + blk[[names[k]]] - 1L, to), pos = seq_along(st),
                 k = k)
    })) |> (\(d) d[order(d$pos, d$k), c("route", "name", "from", "to")])()
  }
  sel <- function(d, scale = NULL, trials = NULL, design = NULL) {
    k <- rep(TRUE, nrow(d))
    if (!is.null(scale)) k <- k & d$scale == scale
    if (!is.null(trials)) k <- k & d$trials %in% trials
    if (!is.null(design)) k <- k & d$design %in% design
    d$cell[k]
  }
  w(rbind(
    tier(c(sel(bin, "log1p", 15L), sel(nsec, design = c("R15_r2_p70", "geo_r3_p70"))),
         1L, 150L),
    tier(sel(bin, "log1p", 15L), 151L, 300L),
    tier(sel(nsec, design = c("R15_r2_p70", "geo_r3_p70")), 151L, 200L),
    tier(c(sel(bin, "conc", 15L), sel(nsec, design = "geo_r3_full")), 1L, 150L),
    tier(sel(nsec, design = "geo_r3_full"), 151L, 200L),
    tier(sel(bin, trials = 60L), 1L, 150L),
    tier(sel(bin, "conc", 15L), 151L, 300L),
    tier(sel(bin, trials = 60L), 151L, 300L)
  ), "sbc.txt")
}
