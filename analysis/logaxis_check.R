# Results of the designs refitted on the log axis, from the collated tables.
#
#   Rscript analysis/logaxis_check.R [<tables file>] [--partial]
#
# The axis of every simulated design comes from the log-axis table. The
# pipeline averages, and the ecxll5 SBC cells, come from the refits in
# data/recfit (`read_stored_cells()`, `read_stored_sbc()`); without them the
# script stops unless `--partial` (pilots only) is given, which skips what
# data/recfit does not cover. Pipeline: weight removed and median errors after
# the refit under rules none, p0125 and p20000. Errors are medians of
# log(estimate / truth), printed as 100 * (exp - 1); a median with
# p_cens >= 0.5 is beyond the tested range. SBC: coverage of the 95% interval
# (rank 3 to 96 of 0 to 99, 0.94 expected) by divergent share, both routes.
args <- commandArgs(trailingOnly = TRUE)
partial <- "--partial" %in% args
args <- args[args != "--partial"]
for (f in c("R/simulate.R", "R/rules.R", "R/part2_average.R", "R/part3_sim.R",
            "R/part4_sim.R", "R/part4_sbc.R", "R/part5_sbc.R", "R/logaxis.R",
            "R/dense.R", "R/priorset.R", "R/sbc2.R", "R/guard.R", "R/recfit.R")) {
  source(f)
}
design <- part2_read_design("data/part2/design.rds")
x <- read_collated(if (length(args)) args[1] else "data/logaxis/logaxis_tables.rds", design)
pct <- function(m) round(100 * (exp(m) - 1))
options(width = 160)

cat("Axis of every simulated design\n")
x$designs |>
  dplyr::mutate(dplyr::across(c(cv_conc, cv_log), \(v) round(v, 3)),
                dplyr::across(c(offset_rule, offset_fitted), \(v) signif(v, 3))) |>
  dplyr::select(study, cell, n_positive, cv_conc, cv_log, axis, offset_rule,
                offset_fitted, results) |>
  as.data.frame() |> print(row.names = FALSE)

cat("\nPipeline, after the refit\n")
st <- read_stored_cells(design, logaxis_scenarios(design)$scenario, partial)
if (NROW(st$avg)) {
  scen <- st$scenarios |>
    dplyr::select(scenario, cell, truth_model, truth_ne, truth_ec10, truth_ec50r) |>
    dplyr::mutate(truth = ifelse(truth_model == "nec4param", "T1", "T2"))
  st$avg |>
    dplyr::filter(route == "refit", rule %in% c("none", "p0125", "p20000")) |>
    dplyr::inner_join(scen, by = "scenario") |>
    dplyr::mutate(
      e_ne = log(ifelse(ne_p_cens >= 0.5, Inf, ne_q50) / truth_ne),
      e_ec10 = log(ifelse(ec10_p_cens >= 0.5, Inf, ec10_q50) / truth_ec10),
      e_ec50r = log(ifelse(ec50r_p_cens >= 0.5, Inf, ec50r_q50) / truth_ec50r),
      rule = factor(rule, c("none", "p0125", "p20000"))
    ) |>
    dplyr::group_by(cell, truth, rule) |>
    dplyr::summarise(n = dplyr::n(), weight_removed = round(stats::median(weight_removed), 2),
                     ne = pct(stats::median(e_ne)), ec10 = pct(stats::median(e_ec10)),
                     ec50r = pct(stats::median(e_ec50r)), .groups = "drop") |>
    as.data.frame() |> print(row.names = FALSE)
} else {
  message("No stored cells read from data/recfit: pipeline skipped")
}

cat("\nSBC, coverage of the 95% interval by divergent share, both routes\n")
brk <- c(-Inf, 0, 0.00125, 0.01, 0.05, 0.10, 0.20, 0.40, Inf)
sbc <- read_stored_sbc(design, list(x), unique(x$sbc_cells$design), partial)
r <- sbc$ranks |>
  dplyr::inner_join(dplyr::select(sbc$diag, cell, i, route, div_ratio),
                    by = c("cell", "i", "route")) |>
  dplyr::filter(quantity %in% c("ec10", "ec50r", "nec", "nsec", "beta")) |>
  dplyr::mutate(bin = cut(div_ratio, brk),
                quantity = factor(quantity, c("ec10", "ec50r", "nec", "nsec", "beta")))
score <- function(d) {
  dplyr::summarise(d, n = dplyr::n(), cov95 = round(mean(rank >= 3 & rank <= 96), 3),
                   below = round(mean(rank <= 2), 3), above = round(mean(rank >= 97), 3),
                   .groups = "drop")
}
for (dz in sort(unique(r$design))) {
  cat("\n", dz, "\n", sep = "")
  r |> dplyr::filter(design == dz) |> dplyr::group_by(quantity, bin) |> score() |>
    as.data.frame() |> print(row.names = FALSE)
}
cat("\nBoth designs pooled, coverage by divergent share\n")
r |> dplyr::group_by(quantity, bin) |> score() |>
  dplyr::select(quantity, bin, n, cov95) |>
  tidyr::pivot_wider(names_from = quantity, values_from = c(n, cov95)) |>
  as.data.frame() |> print(row.names = FALSE)
cat("SBC fit errors:", sum(sbc$draws$fit_error), "of", nrow(sbc$draws), "draws\n")
