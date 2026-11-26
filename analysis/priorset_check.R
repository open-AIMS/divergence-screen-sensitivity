# Each design under both prior sets, from the collated tables.
#
#   Rscript analysis/priorset_check.R [<tables file>] [--partial]
#
# Model average: for each stored cell and its variant, by truth and route,
# the median weight removed and median errors under rules none, p0125 and
# p20000. Single equation: R15's D1, D1_r3 (R15's levels with three
# observations) and the dense design under each set, by stage. SBC: coverage of the 95% interval by the fit's own divergent share
# for R15_r2_p70 and geo_r3_p70_log under each set, with a chi-square test on
# 10 rank bins where a group has at least 50 ranks. Also the regularising
# priors of the binomial variants. The stored model-average cells other than
# the dense and fine designs are read from data/recfit (`read_stored_cells()`)
# and those from data/dense; the stored SBC cells from data/part4 and
# data/logaxis with their ecxll5 cells from data/recfit (`read_stored_sbc()`).
# Without data/recfit the script stops unless `--partial` (pilots only) is
# given, which skips what it does not cover. Errors are medians of
# log(estimate / truth), printed as 100 * (exp - 1); a median with
# p_cens >= 0.5 is beyond the tested range.
args <- commandArgs(trailingOnly = TRUE)
partial <- "--partial" %in% args
args <- args[args != "--partial"]
for (f in c("R/simulate.R", "R/rules.R", "R/part2_average.R", "R/part3_sim.R",
            "R/part3_run.R", "R/part2_run.R", "R/part4_sim.R", "R/part4_sbc.R",
            "R/part5_sbc.R", "R/logaxis.R", "R/dense.R", "R/priorset.R", "R/sbc2.R",
            "R/guard.R", "R/recfit.R")) {
  source(f)
}
design <- part2_read_design()
x <- read_collated(if (length(args)) args[1] else "data/priorset/priorset_tables.rds",
                   design)
pct <- function(m) round(100 * (exp(m) - 1))
options(width = 160)
tables <- c(part4 = "data/part4/part4_tables.rds", logaxis = "data/logaxis/logaxis_tables.rds",
            dense = "data/dense/dense_tables.rds")
stored <- lapply(tables[file.exists(tables)], read_collated, design = design)
cat("Stored tables read:", paste(names(stored), collapse = ", "), "\n")
rs <- recfit_scenarios(design)
stored$recfit <- read_stored_cells(design, intersect(x$scenarios$stored_scenario, rs$scenario),
                                   partial)

cat("\nModel average\n")
truth_cols <- c("scenario", "truth_ne", "truth_ec10", "truth_ec50r")
pairs <- x$scenarios[, c("scenario", "stored_scenario", "cell")]
cell_of <- c(stats::setNames(sub("_(reg|uninf)$", "", pairs$cell), pairs$scenario),
             stats::setNames(sub("_(reg|uninf)$", "", pairs$cell), pairs$stored_scenario))
avg_of <- function(t) {
  if (!NROW(t$avg)) return(NULL)
  dplyr::inner_join(t$avg, dplyr::distinct(t$scenarios[, truth_cols]), by = "scenario")
}
all_avg <- dplyr::bind_rows(avg_of(stored$recfit), avg_of(stored$dense),
                            dplyr::inner_join(x$avg, x$scenarios[, truth_cols], by = "scenario")) |>
  dplyr::filter(scenario %in% names(cell_of), rule %in% c("none", "p0125", "p20000")) |>
  dplyr::mutate(
    cell = unname(cell_of[scenario]), truth = ifelse(is.na(truth_ne), "T2", "T1"),
    e_ne = log(ifelse(ne_p_cens >= 0.5, Inf, ne_q50) / truth_ne),
    e_ec10 = log(ifelse(ec10_p_cens >= 0.5, Inf, ec10_q50) / truth_ec10),
    e_ec50r = log(ifelse(ec50r_p_cens >= 0.5, Inf, ec50r_q50) / truth_ec50r),
    rule = factor(rule, c("none", "p0125", "p20000"))
  )
all_avg |>
  dplyr::group_by(cell, truth, route, rule, prior_type) |>
  dplyr::summarise(n = dplyr::n(), weight_removed = round(stats::median(weight_removed), 2),
                   ne = pct(stats::median(e_ne)), ec10 = pct(stats::median(e_ec10)),
                   ec50r = pct(stats::median(e_ec50r)), .groups = "drop") |>
  as.data.frame() |> print(row.names = FALSE)
if (!is.null(x$datasets) && nrow(x$datasets)) {
  cat("Variant datasets identical to the stored cell's:",
      sum(x$datasets$data_match, na.rm = TRUE), "of", sum(!is.na(x$datasets$data_match)),
      "compared\n")
}

cat("\nSingle equation (nec4param)\n")
p2 <- read_collated("data/part2/part2_tables.rds", design)
d1 <- p2$a_fits[grepl("^A_D1_", p2$a_fits$scenario), ]
d1_truth <- dplyr::bind_rows(lapply(unique(d1$scenario), function(s) {
  t <- part2_truth_all(part2_scenario(design, s))
  data.frame(scenario = s, truth_ne = t[["ne"]], truth_ec10 = t[["ec10"]])
}))
a_truth <- x$a_scenarios[, c("scenario", "truth_ne", "truth_ec10")]
dense_a <- if (!is.null(stored$dense)) {
  dplyr::inner_join(stored$dense$a_eq, stored$dense$a_scenarios[, c("scenario", "truth_ne",
                                                                    "truth_ec10")],
                    by = "scenario")
}
a <- dplyr::bind_rows(
  dplyr::inner_join(d1, d1_truth, by = "scenario"),
  dense_a,
  dplyr::inner_join(x$a_eq, a_truth, by = "scenario")
) |>
  dplyr::mutate(design = ifelse(grepl("^A_D1_r3_", scenario), "D1_r3",
                                ifelse(grepl("_D1_", scenario), "D1", "dense")),
                e_ne = log(ifelse(ne_p_cens >= 0.5, Inf, ne_q50) / truth_ne),
                e_ec10 = log(ifelse(ec10_p_cens >= 0.5, Inf, ec10_q50) / truth_ec10))
a |>
  dplyr::group_by(design, prior_type, stage) |>
  dplyr::summarise(n = dplyr::n(), median_div = signif(stats::median(div_ratio), 2),
                   fail_p0125 = round(mean(div_ratio > 0.00125 | max_rhat > 1.01 |
                                             min_ess < 400), 2),
                   above_20 = round(mean(div_ratio > 0.2), 3),
                   ne = pct(stats::median(e_ne)), ec10 = pct(stats::median(e_ec10)),
                   .groups = "drop") |>
  as.data.frame() |> print(row.names = FALSE)

cat("\nSBC, coverage of the 95% interval by the fit's own divergent share\n")
brk <- c(-Inf, 0, 0.00125, 0.01, 0.05, 0.10, 0.20, 0.40, Inf)
sbc_of <- function(t, designs) {
  if (!NROW(t$sbc_ranks)) return(NULL)
  t$sbc_ranks |>
    dplyr::filter(design %in% designs) |>
    dplyr::inner_join(dplyr::select(t$sbc_diag, cell, i, route, div_ratio),
                      by = c("cell", "i", "route"))
}
ss <- read_stored_sbc(design, stored[c("part4", "logaxis")], c("R15_r2_p70", "geo_r3_p70_log"),
                      partial)
r <- dplyr::bind_rows(sbc_of(list(sbc_ranks = ss$ranks, sbc_diag = ss$diag),
                             c("R15_r2_p70", "geo_r3_p70_log")),
                      sbc_of(x, unique(x$sbc_ranks$design))) |>
  dplyr::filter(quantity %in% c("ec10", "ec50r", "nec", "nsec", "beta")) |>
  dplyr::mutate(base = sub("_(reg|uninf)$", "", design), bin = cut(div_ratio, brk))
chisq_p <- function(rank) {
  if (length(rank) < 50) return(NA_real_)
  stats::chisq.test(tabulate(rank %/% 10L + 1L, 10L), p = rep(0.1, 10))$p.value
}
r |>
  dplyr::group_by(base, prior_type, route, quantity, bin) |>
  dplyr::summarise(n = dplyr::n(), cov95 = round(mean(rank >= 3 & rank <= 96), 3),
                   chisq_p = signif(chisq_p(rank), 2), .groups = "drop") |>
  as.data.frame() |> print(row.names = FALSE)

cat("\nRegularising priors of the binomial variants (nec4param and ecxll4)\n")
x$priors |>
  dplyr::filter(grepl("_bin_log_reg$|binfull_r1_full_log_reg$", scenario),
                model %in% c("nec4param", "ecxll4")) |>
  dplyr::select(scenario, model, parameter, prior, lb, ub) |>
  as.data.frame() |> print(row.names = FALSE)
