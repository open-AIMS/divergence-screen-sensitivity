# Stacking against pseudo-BMA weights at two plateau designs.
#
#   Rscript analysis/stacking_check.R [<tables file>]
#
# For each design, truth, route and weighting method, under rules none, p0125
# and p20000: the median weight removed (each method's own full-set weights),
# the median weight on the six lower-asymptote equations, and the median
# errors of the N(S)EC, EC10 and range EC50. Errors are medians of
# log(estimate / truth), printed as 100 * (exp - 1); a median with
# p_cens >= 0.5 is beyond the tested range.
args <- commandArgs(trailingOnly = TRUE)
x <- readRDS(if (length(args)) args[1] else "data/stacking/stacking_tables.rds")
pct <- function(m) round(100 * (exp(m) - 1))
options(width = 160)
cat("Datasets:", x$meta$n_datasets, " seconds per dataset, median",
    round(stats::median(x$meta$seconds)), "\n")
if (!is.null(x$repro)) {
  cat("Pseudo-BMA rows against the averages of plan section 11:", nrow(x$repro),
      "compared, largest absolute difference", signif(max(x$repro$max_abs_diff), 3), "\n")
}

cat("\nWeight on the lower-asymptote equations in the full set\n")
x$eq |>
  dplyr::inner_join(dplyr::select(x$scenarios, scenario, cell, truth), by = "scenario") |>
  dplyr::group_by(cell, truth, route, scenario, rep) |>
  dplyr::summarise(pbma = sum(wi_pbma[lower]), stack = sum(wi_stack[lower]),
                   .groups = "drop") |>
  dplyr::group_by(cell, truth, route) |>
  dplyr::summarise(n = dplyr::n(), pbma = round(stats::median(pbma), 3),
                   stack = round(stats::median(stack), 3), .groups = "drop") |>
  as.data.frame() |> print(row.names = FALSE)

cat("\nAverages under none, p0125 and p20000\n")
x$avg |>
  dplyr::filter(rule %in% c("none", "p0125", "p20000")) |>
  dplyr::inner_join(x$scenarios, by = "scenario") |>
  dplyr::mutate(
    e_ne = log(ifelse(ne_p_cens >= 0.5, Inf, ne_q50) / truth_ne),
    e_ec10 = log(ifelse(ec10_p_cens >= 0.5, Inf, ec10_q50) / truth_ec10),
    e_ec50r = log(ifelse(ec50r_p_cens >= 0.5, Inf, ec50r_q50) / truth_ec50r),
    rule = factor(rule, c("none", "p0125", "p20000"))
  ) |>
  dplyr::group_by(cell, truth, route, rule, method) |>
  dplyr::summarise(n = dplyr::n(), all_failed = sum(status == "all_failed"),
                   weight_removed = round(stats::median(weight_removed), 2),
                   w_lower = round(stats::median(w_lower, na.rm = TRUE), 2),
                   ne = pct(stats::median(e_ne, na.rm = TRUE)),
                   ec10 = pct(stats::median(e_ec10, na.rm = TRUE)),
                   ec50r = pct(stats::median(e_ec50r, na.rm = TRUE)), .groups = "drop") |>
  as.data.frame() |> print(row.names = FALSE)
