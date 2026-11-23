# Check the range EC50 of the Part 2 averaging stage against bayesnec itself.
#
#   Rscript analysis/part2_equivalence.R <pilot root>
#
# For each pilot replicate of arm B, the primary set is amended to the
# equations passing two rules, after set.seed() with the seed the averaging
# stage used, and ecx(type = "range") on the amended set is compared with the
# stored rule average, with the draw seed and EC10 as checks that the rule was
# reweighted identically. Writes data/part2/equivalence.rds.
args <- commandArgs(trailingOnly = TRUE)
root <- args[1]
for (f in c("R/rules.R", "R/average.R", "R/part1_record.R", "R/simulate.R",
            "R/part2_fit.R", "R/part2_summary.R", "R/part2_run.R",
            "R/part2_average.R")) {
  source(f)
}
suppressPackageStartupMessages(library(bayesnec))
design <- part2_read_design("data/part2/design.rds")
rows <- list()
for (sc in c("B_T1", "B_T2")) {
  spec <- part2_scenario(design, sc)
  a <- readRDS(file.path(root, "average", sc, "rep_001.rds"))
  x <- readRDS(part2_paths(root, sc, 1)$fit_primary)
  avg <- a$avg[a$avg$route == "primary", ]
  ok <- avg[avg$status == "ok" & nzchar(avg$models_dropped), ]
  for (r in utils::head(ok$rule[order(ok$n_pass)], 2)) {
    row <- ok[ok$rule == r, ]
    t0 <- proc.time()[["elapsed"]]
    set.seed(row$seed)
    y <- suppressWarnings(suppressMessages(
      bayesnec::amend(x, drop = strsplit(row$models_dropped, ",")[[1]])
    ))
    ref <- suppressWarnings(suppressMessages(
      bayesnec::ecx(y, ecx_val = 50, type = "range")
    ))
    ref10 <- suppressWarnings(suppressMessages(bayesnec::ecx(y, ecx_val = 10)))
    rows[[length(rows) + 1]] <- data.frame(
      scenario = sc, rule = r, n_pass = row$n_pass,
      draw_seed_equal = isTRUE(all.equal(as.numeric(y$w_draw_seed),
                                         row$draw_seed)),
      ec50r_fast = row$ec50r_q50, ec50r_ref = unname(ref[1]),
      ec50r_lo_fast = row$ec50r_q025, ec50r_lo_ref = unname(ref[2]),
      ec50r_hi_fast = row$ec50r_q975, ec50r_hi_ref = unname(ref[3]),
      ec10_fast = row$ec10_q50, ec10_ref = unname(ref10[1]),
      ref_seconds = proc.time()[["elapsed"]] - t0
    )
  }
}
out <- do.call(rbind, rows)
print(out)
saveRDS(out, "data/part2/equivalence.rds")
