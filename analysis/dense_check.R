# Results of the dense design against R15's design, from the collated tables.
#
#   Rscript analysis/dense_check.R [<tables file>]
#
# Prints the derivation of the dense and fine levels, then for each arm the
# dense design beside R15's: the model-average arm, with the fine design,
# against R15_r2_p70 (Part 2's arm B as averaged by Part 3) and R15_r2_full;
# the single-equation arm against Part 2's D1; the SBC against Part 4's
# R15_r2_p70 cells. Errors are medians of
# log(estimate / truth), printed as 100 * (exp - 1); a median with
# p_cens >= 0.5 is beyond the tested range. SBC coverage is of the 95% interval
# (rank 3 to 96 of 0 to 99, 0.94 expected).
args <- commandArgs(trailingOnly = TRUE)
x <- readRDS(if (length(args)) args[1] else "data/dense/dense_tables.rds")
for (f in c("R/simulate.R", "R/rules.R", "R/part2_average.R", "R/part3_sim.R",
            "R/part4_sim.R", "R/part4_sbc.R", "R/part5_sbc.R", "R/logaxis.R",
            "R/dense.R", "R/priorset.R")) {
  source(f)
}
design <- part2_read_design("data/part2/design.rds")
pct <- function(m) round(100 * (exp(m) - 1))
options(width = 160)

cat("Derivation of the dense levels\n")
print(x$derivation$chosen, row.names = FALSE)
cat("levels:", paste(signif(x$derivation$levels, 4), collapse = ", "), "\n")
print(x$derivation$declines, row.names = FALSE)
cat("Ratios giving the most levels inside the four declines\n")
x$derivation$scan |>
  dplyr::group_by(ratio) |>
  dplyr::summarise(total = sum(n_inside), fewest = min(n_inside), .groups = "drop") |>
  dplyr::filter(total == max(total)) |>
  as.data.frame() |> print(row.names = FALSE)

cat("\nDerivation of the fine levels\n")
print(x$fine_derivation$chosen, row.names = FALSE)
cat("levels:", paste(signif(x$fine_derivation$levels, 4), collapse = ", "), "\n")
print(x$fine_derivation$declines, row.names = FALSE)
cat("Levels inside each T1 decline, from 1.18 to just below the feasible ratios\n")
x$fine_derivation$scan |>
  dplyr::filter(ratio >= x$fine_derivation$chosen$feasible_lo - 0.0005 - 1e-9,
                grepl("^T1_", scenario)) |>
  dplyr::group_by(ratio) |>
  dplyr::summarise(t1_fewest = min(n_inside), .groups = "drop") |>
  dplyr::arrange(dplyr::desc(ratio)) |>
  as.data.frame() |> print(row.names = FALSE)

cat("\nModel-average arm\n")
p3 <- read_collated("data/part3/part3_tables.rds", design)
r15 <- c(B_T1 = "T1_R15_r2_p70", B_T2 = "T2_R15_r2_p70")
# Part 3's scenario table holds the truths of Part 2's arm B (B_T1, B_T2).
truths <- dplyr::bind_rows(
  x$scenarios |> dplyr::select(scenario, truth_ne, truth_ec10, truth_ec50r),
  p3$scenarios |> dplyr::select(scenario, truth_ne, truth_ec10, truth_ec50r)
)
stopifnot(!anyDuplicated(truths$scenario), all(names(r15) %in% truths$scenario))
lab <- function(s) {
  s <- ifelse(s %in% names(r15), r15[s], s)
  data.frame(truth = sub("_.*", "", s),
             design = ifelse(grepl("dense", s), "dense", ifelse(grepl("fine", s), "fine", "R15")),
             plateau = ifelse(grepl("full", s), "full", "p70"))
}
keep <- c(x$scenarios$scenario, names(r15), "T1_R15_r2_full", "T2_R15_r2_full")
avg <- dplyr::bind_rows(x$avg, p3$avg) |>
  dplyr::filter(scenario %in% keep, rule %in% c("none", "p0125", "p20000")) |>
  dplyr::inner_join(truths, by = "scenario") |>
  dplyr::mutate(
    e_ne = log(ifelse(ne_p_cens >= 0.5, Inf, ne_q50) / truth_ne),
    e_ec10 = log(ifelse(ec10_p_cens >= 0.5, Inf, ec10_q50) / truth_ec10),
    e_ec50r = log(ifelse(ec50r_p_cens >= 0.5, Inf, ec50r_q50) / truth_ec50r)
  )
avg <- cbind(avg, lab(avg$scenario))
avg |>
  dplyr::mutate(rule = factor(rule, c("none", "p0125", "p20000"))) |>
  dplyr::group_by(plateau, truth, route, rule, design) |>
  dplyr::summarise(n = dplyr::n(), weight_removed = round(stats::median(weight_removed), 2),
                   ne = pct(stats::median(e_ne)), ec10 = pct(stats::median(e_ec10)),
                   ec50r = pct(stats::median(e_ec50r)), .groups = "drop") |>
  as.data.frame() |> print(row.names = FALSE)
cat("Divergent share by equation, default fits\n")
eq <- dplyr::bind_rows(x$eq, p3$eq) |>
  dplyr::filter(scenario %in% keep, route == "primary")
eq <- cbind(eq, lab(eq$scenario))
eq |>
  dplyr::group_by(plateau, model, design) |>
  dplyr::summarise(n = dplyr::n(), median_div = signif(stats::median(div_ratio), 2),
                   fail_p0125 = round(mean(!pass_p0125), 2),
                   above_20 = round(mean(div_ratio > 0.2), 3), .groups = "drop") |>
  tidyr::pivot_wider(names_from = design, values_from = c(n, median_div, fail_p0125, above_20)) |>
  as.data.frame() |> print(row.names = FALSE)

cat("\nSingle-equation arm (nec4param)\n")
p2 <- read_collated("data/part2/part2_tables.rds", design)
d1 <- p2$a_fits[grepl("^A_D1_", p2$a_fits$scenario), ]
d1_truth <- dplyr::bind_rows(lapply(unique(d1$scenario), function(s) {
  t <- part2_truth_all(part2_scenario(design, s))
  data.frame(scenario = s, truth_ne = t[["ne"]], truth_ec10 = t[["ec10"]],
             truth_ec50r = t[["ec50r"]])
}))
a <- dplyr::bind_rows(
  x$a_eq |>
    dplyr::inner_join(dplyr::select(x$a_scenarios, scenario, truth_ne, truth_ec10,
                                    truth_ec50r), by = "scenario") |>
    dplyr::mutate(design = "dense"),
  d1 |> dplyr::inner_join(d1_truth, by = "scenario") |> dplyr::mutate(design = "D1")
) |>
  dplyr::mutate(
    pos = sub("^A_(dense|D1)_([a-z]+)_k([0-9]+)$", "\\2", scenario),
    k = as.integer(sub("^A_(dense|D1)_([a-z]+)_k([0-9]+)$", "\\3", scenario)),
    e_ne = log(ifelse(ne_p_cens >= 0.5, Inf, ne_q50) / truth_ne),
    e_ec10 = log(ifelse(ec10_p_cens >= 0.5, Inf, ec10_q50) / truth_ec10)
  )
a |>
  dplyr::group_by(design, stage) |>
  dplyr::summarise(n = dplyr::n(), median_div = signif(stats::median(div_ratio), 2),
                   any_div = round(mean(n_div > 0), 2), fail_p0125 = round(mean(!pass_p0125), 2),
                   above_20 = round(mean(div_ratio > 0.2), 3),
                   fail_rhat_ess = round(mean(max_rhat > 1.01 | min_ess < 400), 2),
                   ne = pct(stats::median(e_ne)), ec10 = pct(stats::median(e_ec10)),
                   .groups = "drop") |>
  as.data.frame() |> print(row.names = FALSE)
a |>
  dplyr::filter(stage == "primary") |>
  dplyr::group_by(design, pos, k) |>
  dplyr::summarise(n = dplyr::n(), median_div = signif(stats::median(div_ratio), 2),
                   fail_p0125 = round(mean(!pass_p0125), 2),
                   ne = pct(stats::median(e_ne)), ec10 = pct(stats::median(e_ec10)),
                   .groups = "drop") |>
  as.data.frame() |> print(row.names = FALSE)

cat("\nSBC, coverage of the 95% interval by the fit's own divergent share\n")
p4 <- read_collated("data/part4/part4_tables.rds", design)
brk <- c(-Inf, 0, 0.00125, 0.01, 0.05, 0.10, 0.20, 0.40, Inf)
sbc <- function(t, design_id) {
  t$sbc_ranks |>
    dplyr::filter(design == design_id) |>
    dplyr::inner_join(dplyr::select(t$sbc_diag, cell, i, route, div_ratio),
                      by = c("cell", "i", "route"))
}
r <- dplyr::bind_rows(sbc(x, "dense_r3_p70"), sbc(p4, "R15_r2_p70")) |>
  dplyr::filter(quantity %in% c("ec10", "ec50r", "nec", "nsec", "beta")) |>
  dplyr::mutate(bin = cut(div_ratio, brk))
r |>
  dplyr::group_by(design, route, quantity, bin) |>
  dplyr::summarise(n = dplyr::n(), cov95 = round(mean(rank >= 3 & rank <= 96), 3),
                   .groups = "drop") |>
  as.data.frame() |> print(row.names = FALSE)
cat("Share of SBC fits above 20% divergent, by equation and route\n")
dplyr::bind_rows(x$sbc_diag, p4$sbc_diag[p4$sbc_diag$design == "R15_r2_p70", ]) |>
  dplyr::group_by(design, model, route) |>
  dplyr::summarise(n = dplyr::n(), median_div = signif(stats::median(div_ratio), 2),
                   above_20 = round(mean(div_ratio > 0.2), 3), .groups = "drop") |>
  as.data.frame() |> print(row.names = FALSE)
cat("SBC fit errors:", sum(x$sbc_draws$fit_error), "of", nrow(x$sbc_draws), "draws\n")
