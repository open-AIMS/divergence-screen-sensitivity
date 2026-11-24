# Results of the designs refitted on the log axis, from the collated tables.
#
#   Rscript analysis/logaxis_check.R [<tables file>]
#
# Pipeline: weight removed and median errors after the refit under rule none,
# rule p0125, the ruling, and the ruling with the 20% limit, evaluated as in
# section 8 of analysis/ruling_evidence.R. Errors are medians of
# log(estimate / truth), printed as 100 * (exp - 1); a median with
# p_cens >= 0.5 is beyond the tested range. SBC: coverage of the 95% interval
# (rank 3 to 96 of 0 to 99, 0.94 expected) by divergent share, both routes.
args <- commandArgs(trailingOnly = TRUE)
x <- readRDS(if (length(args)) args[1] else "data/logaxis/logaxis_tables.rds")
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
scen <- x$scenarios |>
  dplyr::select(scenario, cell, truth_model, truth_ne, truth_ec10, truth_ec50r) |>
  dplyr::mutate(truth = ifelse(truth_model == "nec4param", "T1", "T2"))
avg <- x$avg |>
  dplyr::filter(route == "refit") |>
  dplyr::inner_join(scen, by = "scenario") |>
  dplyr::mutate(
    e_ne = log(ifelse(ne_p_cens >= 0.5, Inf, ne_q50) / truth_ne),
    e_ec10 = log(ifelse(ec10_p_cens >= 0.5, Inf, ec10_q50) / truth_ec10),
    e_ec50r = log(ifelse(ec50r_p_cens >= 0.5, Inf, ec50r_q50) / truth_ec50r)
  )
# Where the divergence-only weight exceeds 0.5 the ruling keeps those
# equations (rule none) and, with the 20% limit, drops those above 20% (rule
# p20000); otherwise it is rule p0125.
w_div <- x$eq |>
  dplyr::filter(route == "refit") |>
  dplyr::group_by(scenario, rep) |>
  dplyr::summarise(w_div_only = sum(wi_full[pass_none & !pass_p0125]), .groups = "drop")
ruled <- avg |>
  dplyr::inner_join(w_div, by = c("scenario", "rep")) |>
  dplyr::mutate(keep = w_div_only > 0.5)
both <- dplyr::bind_rows(
  ruled |> dplyr::filter(rule %in% c("none", "p0125")),
  ruled |> dplyr::filter((keep & rule == "none") | (!keep & rule == "p0125")) |>
    dplyr::mutate(rule = "ruling"),
  ruled |> dplyr::filter((keep & rule == "p20000") | (!keep & rule == "p0125")) |>
    dplyr::mutate(rule = "ruling_20pct")
) |>
  dplyr::mutate(rule = factor(rule, c("none", "p0125", "ruling", "ruling_20pct")))
both |>
  dplyr::group_by(cell, truth, rule) |>
  dplyr::summarise(n = dplyr::n(), weight_removed = round(stats::median(weight_removed), 2),
                   ne = pct(stats::median(e_ne)), ec10 = pct(stats::median(e_ec10)),
                   ec50r = pct(stats::median(e_ec50r)), .groups = "drop") |>
  as.data.frame() |> print(row.names = FALSE)
cat("Share of datasets whose divergence-only weight exceeds 0.5\n")
ruled |>
  dplyr::filter(rule == "none") |>
  dplyr::group_by(cell, truth) |>
  dplyr::summarise(n = dplyr::n(), keep = round(mean(keep), 2), .groups = "drop") |>
  as.data.frame() |> print(row.names = FALSE)

cat("\nSBC, coverage of the 95% interval by divergent share, both routes\n")
brk <- c(-Inf, 0, 0.00125, 0.01, 0.05, 0.10, 0.20, 0.40, Inf)
r <- x$sbc_ranks |>
  dplyr::inner_join(dplyr::select(x$sbc_diag, cell, i, route, div_ratio),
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
cat("SBC fit errors:", sum(x$sbc_draws$fit_error), "of", nrow(x$sbc_draws), "draws\n")
