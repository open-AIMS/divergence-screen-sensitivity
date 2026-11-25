# The stored results with ecxll5 refitted at the production commit (plan section 11).
#
#   Rscript analysis/recfit_check.R [<tables file>]
#
# By prior set and part: the share of datasets in which ecxll5 fitted at
# bd160b83 and at the production commit, and its median divergent share; by
# cell, truth, route and rule (none, p0125, p20000): the median weight removed
# and the median errors of the N(S)EC, EC10 and range EC50 before and after the
# refit, where the stored tables are collated; for the refitted SBC cells,
# whether the rebuilt prior files repeat the stored ones, fit errors, and the
# coverage of the first runs' ranks. Errors are medians of log(estimate /
# truth), printed as 100 * (exp - 1); a median with p_cens >= 0.5 is beyond
# the tested range. Coverage is rank 3-96 of 99 (expected 0.94).
args <- commandArgs(trailingOnly = TRUE)
for (f in c("R/simulate.R", "R/rules.R", "R/part3_sim.R", "R/part4_sim.R",
            "R/part4_sbc.R", "R/part5_sbc.R", "R/logaxis.R", "R/dense.R",
            "R/priorset.R")) {
  source(f)
}
design <- part2_read_design()
x <- read_collated(if (length(args)) args[1] else "data/recfit/recfit_tables.rds", design)
pct <- function(m) round(100 * (exp(m) - 1))
options(width = 160)
sc <- x$scenarios[, c("scenario", "cell", "truth_model", "source", "superseded",
                      "prior_type", "truth_ne", "truth_ec10", "truth_ec50r")]

cat("ecxll5 fitted at bd160b83 and at the production commit\n")
key <- unique(x$avg[, c("scenario", "rep")])
fitted <- function(d, route) {
  d <- d[d$route == route, ]
  paste(key$scenario, key$rep) %in% paste(d$scenario, d$rep)
}
new_fit <- x$ecxll5[x$ecxll5$fitted, ]
cmp <- dplyr::bind_rows(lapply(c("primary", "refit"), function(r) {
  data.frame(key, route = r, stored = fitted(x$stored_ecxll5, r), refit = fitted(new_fit, r))
}))
cmp |>
  dplyr::inner_join(sc, by = "scenario") |>
  dplyr::group_by(prior_type, source, route) |>
  dplyr::summarise(datasets = dplyr::n(), fitted_stored = sum(stored),
                   fitted_refit = sum(refit), .groups = "drop") |>
  as.data.frame() |> print(row.names = FALSE)
cat("\nMedian divergent share of ecxll5, primary route\n")
dplyr::bind_rows(
  cbind(commit = "bd160b83", x$stored_ecxll5[x$stored_ecxll5$route == "primary",
                                             c("scenario", "div_ratio")]),
  cbind(commit = "production", x$ecxll5[x$ecxll5$route == "primary" & x$ecxll5$fitted,
                                        c("scenario", "div_ratio")])
) |>
  dplyr::inner_join(sc, by = "scenario") |>
  dplyr::group_by(prior_type, source, commit) |>
  dplyr::summarise(n = dplyr::n(), div_ratio = round(stats::median(div_ratio), 3),
                   above_20pct = sum(div_ratio > 0.2), .groups = "drop") |>
  as.data.frame() |> print(row.names = FALSE)

errors <- function(avg) {
  avg$prior_type <- NULL
  avg |>
    dplyr::filter(rule %in% c("none", "p0125", "p20000")) |>
    dplyr::inner_join(sc, by = "scenario") |>
    dplyr::mutate(
      e_ne = log(ifelse(ne_p_cens >= 0.5, Inf, ne_q50) / truth_ne),
      e_ec10 = log(ifelse(ec10_p_cens >= 0.5, Inf, ec10_q50) / truth_ec10),
      e_ec50r = log(ifelse(ec50r_p_cens >= 0.5, Inf, ec50r_q50) / truth_ec50r)
    ) |>
    dplyr::group_by(prior_type, cell, truth_model, route, rule) |>
    dplyr::summarise(n = dplyr::n(), weight_removed = round(stats::median(weight_removed), 2),
                     ne = pct(stats::median(e_ne, na.rm = TRUE)),
                     ec10 = pct(stats::median(e_ec10, na.rm = TRUE)),
                     ec50r = pct(stats::median(e_ec50r, na.rm = TRUE)), .groups = "drop")
}
stored_files <- c("data/part3/part3_tables.rds", "data/part4/part4_tables.rds",
                  "data/logaxis/logaxis_tables.rds")
stored <- dplyr::bind_rows(lapply(stored_files[file.exists(stored_files)], function(f) {
  a <- readRDS(f)$avg
  a <- a[paste(a$scenario, a$rep) %in% paste(key$scenario, key$rep), ]
  a[, intersect(names(x$avg), names(a))]
}))
cat("\nAverages before (bd160b83) and after the refit, datasets refitted so far\n")
both <- dplyr::full_join(errors(stored), errors(x$avg),
                         by = c("prior_type", "cell", "truth_model", "route", "rule"),
                         suffix = c("_stored", "_refit"))
print(as.data.frame(both), row.names = FALSE)

if (!is.null(x$sbc_draws) && nrow(x$sbc_draws)) {
  cat("\nRefitted SBC cells\n")
  print(x$prior_compare, row.names = FALSE)
  x$sbc_draws |>
    dplyr::group_by(cell, prior_type) |>
    dplyr::summarise(draws = dplyr::n(), fit_errors = sum(fit_error),
                     refit_errors = sum(refit_error),
                     theta_identical = sum(stored_theta_match %in% TRUE),
                     data_max_diff = signif(max(stored_data_max_diff, na.rm = TRUE), 2),
                     .groups = "drop") |>
    as.data.frame() |> print(row.names = FALSE)
  x$sbc_ranks |>
    dplyr::filter(quantity %in% c("ec10", "ec50r", "nec", "nsec", "beta", "f")) |>
    dplyr::group_by(cell, route, quantity) |>
    dplyr::summarise(n = dplyr::n(), covered = round(mean(rank >= 3 & rank <= 96), 3),
                     .groups = "drop") |>
    as.data.frame() |> print(row.names = FALSE)
  x$sbc2_draws |>
    dplyr::group_by(cell) |>
    dplyr::summarise(second_runs = dplyr::n(), fit_errors = sum(fit_error),
                     .groups = "drop") |>
    as.data.frame() |> print(row.names = FALSE)
}
