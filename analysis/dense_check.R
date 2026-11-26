# Results of the dense and fine designs against R15's design, from the
# collated tables, each comparison within one prior set (plan section 8).
#
#   Rscript analysis/dense_check.R [<tables file>] [--partial]
#
# Prints the derivations of the dense and fine levels, then:
# - model average: the dense and fine designs against R15_r3_p70 and
#   R15_r3_full (R15's levels, three observations), with R15_r2_* (the
#   motivating record's design) beside them; stored cells from data/recfit
#   (`read_stored_cells()`) and their prior-set variants from data/priorset;
# - single equation: the dense cells against D1_r3 (R15's levels with three
#   observations, so that only the levels differ), with Part 2's D1 (two
#   observations) beside them, from data/part2, data/dense and data/priorset;
# - SBC: dense_r3_p70 against R15_r2_p70_uninf (both the default set), by the
#   second run's divergent share and by the fit's own (data/sbc2), with the
#   share of first runs above 20% divergent.
# Tables not yet collated are skipped with a message, except data/recfit:
# without it the script stops unless `--partial` (pilots only) is given, which
# skips the stored cells it does not cover. Errors are medians of
# log(estimate / truth), printed as 100 * (exp - 1); a median with
# p_cens >= 0.5 is beyond the tested range. SBC coverage is of the 95%
# interval (rank 3 to 96 of 0 to 99, 0.94 expected), with a chi-square test on
# 10 rank bins where a group has at least 50 ranks.
args <- commandArgs(trailingOnly = TRUE)
partial <- "--partial" %in% args
args <- args[args != "--partial"]
for (f in c("R/simulate.R", "R/rules.R", "R/part2_average.R", "R/part3_sim.R",
            "R/part4_sim.R", "R/part4_sbc.R", "R/part5_sbc.R", "R/logaxis.R",
            "R/dense.R", "R/priorset.R", "R/guard.R", "R/recfit.R")) {
  source(f)
}
design <- part2_read_design("data/part2/design.rds")
x <- read_collated(if (length(args)) args[1] else "data/dense/dense_tables.rds", design)
pct <- function(m) round(100 * (exp(m) - 1))
options(width = 160)
read_if <- function(f) {
  if (file.exists(f)) return(read_collated(f, design))
  message("not collated yet: ", f)
  NULL
}
p2 <- read_if("data/part2/part2_tables.rds")
ps <- read_if("data/priorset/priorset_tables.rds")
s2 <- read_if("data/sbc2/sbc2_tables.rds")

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

# The design a scenario belongs to, without truth or prior-set labels.
design_of <- function(s) {
  s <- ifelse(s %in% c("B_T1", "B_T2"), "R15_r2_p70", s)
  sub("_(reg|uninf)$", "", sub("^T[12]_", "", s))
}
order_designs <- c("R15_r3_p70", "R15_r3_full", "R15_r2_p70", "R15_r2_full",
                   "dense_r3_p70", "dense_r3_full", "fine_r3_p70", "fine_r3_full")
rs <- recfit_scenarios(design)
st <- read_stored_cells(design, rs$scenario[design_of(rs$scenario) %in% order_designs &
                                              !rs$superseded], partial)

cat("\nModel-average arm, within each prior set\n")
truth_cols <- c("scenario", "truth_ne", "truth_ec10", "truth_ec50r")
with_truth <- function(t) {
  if (is.null(t) || !NROW(t$avg)) return(NULL)
  dplyr::inner_join(t$avg, dplyr::distinct(t$scenarios[, truth_cols]), by = "scenario")
}
avg <- dplyr::bind_rows(with_truth(x), with_truth(st), with_truth(ps))
if (NROW(avg)) {
  avg <- avg |>
    dplyr::mutate(design = design_of(scenario)) |>
    dplyr::filter(design %in% order_designs, rule %in% c("none", "p0125", "p20000")) |>
    dplyr::mutate(
      truth = ifelse(is.na(truth_ne), "T2", "T1"),
      plateau = ifelse(grepl("full", design), "full", "p70"),
      design = factor(design, order_designs), rule = factor(rule, c("none", "p0125", "p20000")),
      e_ne = log(ifelse(ne_p_cens >= 0.5, Inf, ne_q50) / truth_ne),
      e_ec10 = log(ifelse(ec10_p_cens >= 0.5, Inf, ec10_q50) / truth_ec10),
      e_ec50r = log(ifelse(ec50r_p_cens >= 0.5, Inf, ec50r_q50) / truth_ec50r)
    )
  avg |>
    dplyr::group_by(prior_type, plateau, truth, route, rule, design) |>
    dplyr::summarise(n = dplyr::n(), weight_removed = round(stats::median(weight_removed), 2),
                     ne = pct(stats::median(e_ne)), ec10 = pct(stats::median(e_ec10)),
                     ec50r = pct(stats::median(e_ec50r)), .groups = "drop") |>
    as.data.frame() |> print(row.names = FALSE)
} else {
  message("No model-average datasets read")
}
cat("Divergent share by equation, default fits, within each prior set\n")
eq <- dplyr::bind_rows(lapply(list(x$eq, st$eq, ps$eq), function(e) if (NROW(e)) e))
if (NROW(eq)) {
  eq |>
    dplyr::mutate(design = design_of(scenario)) |>
    dplyr::filter(design %in% order_designs, route == "primary") |>
    dplyr::mutate(design = factor(design, order_designs)) |>
    dplyr::group_by(prior_type, design, model) |>
    dplyr::summarise(n = dplyr::n(), median_div = signif(stats::median(div_ratio), 2),
                     fail_p0125 = round(mean(!pass_p0125), 2),
                     above_20 = round(mean(div_ratio > 0.2), 3), .groups = "drop") |>
    as.data.frame() |> print(row.names = FALSE)
} else {
  message("No model-average equation rows read")
}

cat("\nSingle-equation arm (nec4param), within each prior set: the dense design against",
    "D1_r3 (R15's levels, three observations), with D1 (two observations) beside it\n")
d1 <- if (!is.null(p2)) p2$a_fits[grepl("^A_D1_", p2$a_fits$scenario), ]
d1_truth <- dplyr::bind_rows(lapply(unique(d1$scenario), function(s) {
  t <- part2_truth_all(part2_scenario(design, s))
  data.frame(scenario = s, truth_ne = t[["ne"]], truth_ec10 = t[["ec10"]])
}))
a_truth <- function(t) t$a_scenarios[, c("scenario", "truth_ne", "truth_ec10")]
a <- dplyr::bind_rows(
  if (!is.null(d1)) dplyr::inner_join(d1, d1_truth, by = "scenario"),
  dplyr::inner_join(x$a_eq, a_truth(x), by = "scenario"),
  if (!is.null(ps)) dplyr::inner_join(ps$a_eq, a_truth(ps), by = "scenario")
) |>
  dplyr::mutate(
    design = factor(ifelse(grepl("^A_D1_r3_", scenario), "D1_r3",
                           ifelse(grepl("^A_D1_", scenario), "D1", "dense")),
                    c("dense", "D1_r3", "D1")),
    pos = sub("^A_(dense|D1_r3|D1)_([a-z]+)_k([0-9]+).*$", "\\2", scenario),
    k = as.integer(sub("^A_(dense|D1_r3|D1)_([a-z]+)_k([0-9]+).*$", "\\3", scenario)),
    e_ne = log(ifelse(ne_p_cens >= 0.5, Inf, ne_q50) / truth_ne),
    e_ec10 = log(ifelse(ec10_p_cens >= 0.5, Inf, ec10_q50) / truth_ec10),
    fail_p0125 = div_ratio > 0.00125 | max_rhat > 1.01 | min_ess < 400
  )
a |>
  dplyr::group_by(prior_type, stage, design) |>
  dplyr::summarise(n = dplyr::n(), median_div = signif(stats::median(div_ratio), 2),
                   any_div = round(mean(n_div > 0), 2), fail_p0125 = round(mean(fail_p0125), 2),
                   above_20 = round(mean(div_ratio > 0.2), 3),
                   fail_rhat_ess = round(mean(max_rhat > 1.01 | min_ess < 400), 2),
                   ne = pct(stats::median(e_ne)), ec10 = pct(stats::median(e_ec10)),
                   .groups = "drop") |>
  as.data.frame() |> print(row.names = FALSE)
a |>
  dplyr::filter(stage == "primary") |>
  dplyr::group_by(prior_type, pos, k, design) |>
  dplyr::summarise(n = dplyr::n(), median_div = signif(stats::median(div_ratio), 2),
                   fail_p0125 = round(mean(fail_p0125), 2),
                   ne = pct(stats::median(e_ne)), ec10 = pct(stats::median(e_ec10)),
                   .groups = "drop") |>
  as.data.frame() |> print(row.names = FALSE)

cat("\nSBC: dense_r3_p70 against R15_r2_p70_uninf (default set)\n")
brk <- c(-Inf, 0, 0.00125, 0.01, 0.05, 0.10, 0.20, 0.40, Inf)
sbc_designs <- c("dense_r3_p70", "R15_r2_p70_uninf")
chisq_p <- function(rank) {
  if (length(rank) < 50) return(NA_real_)
  stats::chisq.test(tabulate(rank %/% 10L + 1L, 10L), p = rep(0.1, 10))$p.value
}
cover <- function(dat, bin_by) {
  dat |>
    dplyr::filter(quantity %in% c("ec10", "ec50r", "nec", "nsec", "beta")) |>
    dplyr::mutate(bin = cut(.data[[bin_by]], brk)) |>
    dplyr::group_by(design, quantity, bin) |>
    dplyr::summarise(n = dplyr::n(), cov95 = round(mean(rank >= 3 & rank <= 96), 3),
                     chisq_p = signif(chisq_p(rank), 2), .groups = "drop") |>
    as.data.frame()
}
if (!is.null(s2)) {
  pr <- s2$paired[s2$paired$design %in% sbc_designs & s2$paired$route == "primary", ]
  cat("First runs by the second run's divergent share\n")
  print(cover(pr, "div_second"), row.names = FALSE)
  cat("First runs by their own divergent share\n")
  print(cover(pr, "div_own"), row.names = FALSE)
}
cat("Share of first-run SBC fits above 20% divergent, by equation and route\n")
dplyr::bind_rows(lapply(list(x$sbc_diag, ps$sbc_diag), function(d) if (NROW(d)) d),
                 data.frame(design = character(), model = character(), route = character(),
                            div_ratio = numeric())) |>
  dplyr::filter(design %in% sbc_designs) |>
  dplyr::group_by(design, model, route) |>
  dplyr::summarise(n = dplyr::n(), median_div = signif(stats::median(div_ratio), 2),
                   above_20 = round(mean(div_ratio > 0.2), 3), .groups = "drop") |>
  as.data.frame() |> print(row.names = FALSE)
cat("SBC fit errors:", sum(x$sbc_draws$fit_error), "of", nrow(x$sbc_draws), "dense draws\n")
