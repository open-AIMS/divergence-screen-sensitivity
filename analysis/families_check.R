# Results of the families analysis from the collated tables, each comparison
# within one prior set (plan section 6).
#
#   Rscript analysis/families_check.R [<tables file>] [--partial]
#
# Prints
# - the dispersion of the records, the values the designs use, and the
#   coefficient of variation at the control of each design of geo_r3_p70_log;
# - the equations of each set that bnec() did not fit;
# - pipeline, negative binomial and beta-binomial: median weight removed and
#   median errors under rules none, p0125 and p20000, beside the Gaussian,
#   Gamma and binomial cells of the same design under the same prior set, and
#   the divergent share of each equation;
# - pipeline, the `all` set: the same summaries beside the decline set fitted
#   to the same datasets, the paired differences between the two sets, and
#   the weight the hormesis equations receive under each rule;
# - SBC, for each family and prior set: coverage of the 95% interval of the
#   first run's default-route ranks by the second run's divergent share (the
#   primary summary of plan section 3) and by their own, and of the second
#   run's ranks by the first run's default-route share and by their own, with
#   Clopper-Pearson 95% intervals as analysis/sbc2_check.R gives them; and the
#   share of fits above 20% divergent.
# Stored comparators come from data/recfit (`read_stored_cells()`) and their
# prior-set variants from data/priorset, whose cells must be complete. Without
# either table, or with a table collated with `--partial`, the script stops
# unless `--partial` (pilots only) is given. Errors are medians of
# log(estimate / truth), printed as 100 * (exp - 1); a median with
# p_cens >= 0.5 is beyond the tested range. SBC coverage is of the 95%
# interval (rank 3 to 96 of 0 to 99, 0.94 expected), with a chi-square test on
# 10 rank bins where a group has at least 50 ranks.
args <- commandArgs(trailingOnly = TRUE)
partial <- "--partial" %in% args
args <- args[args != "--partial"]
for (f in c("R/simulate.R", "R/rules.R", "R/part2_average.R", "R/part3_sim.R",
            "R/part4_sim.R", "R/part4_sbc.R", "R/part4_score.R", "R/part5_sbc.R",
            "R/logaxis.R", "R/dense.R", "R/priorset.R", "R/sbc2.R", "R/guard.R",
            "R/recfit.R", "R/families.R")) {
  source(f)
}
design <- part2_read_design("data/part2/design.rds")
x <- readRDS(if (length(args)) args[1] else "data/families/families_tables.rds")
if (!isFALSE(x$meta$partial) && !partial) {
  stop("the tables were collated with --partial; run with --partial to read them",
       call. = FALSE)
}
pct <- function(m) round(100 * (exp(m) - 1))
options(width = 180)
sc <- x$scenarios
others <- c("T1_geo_r3_p70_gam_log", "T2_geo_r3_p70_gam_log", "T1_geo_r3_p70_bin_log",
            "T2_geo_r3_p70_bin_log")
stored_ids <- intersect(c(sc$comparator, others), recfit_scenarios(design)$scenario)
st <- read_stored_cells(design, stored_ids, partial)
pv <- priorset_scenarios(design)
variant_ids <- intersect(c(sc$comparator, paste0(others, "_reg")), pv$scenario)
ps <- if (file.exists("data/priorset/priorset_tables.rds")) {
  read_collated("data/priorset/priorset_tables.rds", design)
} else if (partial) {
  message("not collated yet: data/priorset/priorset_tables.rds; its variants are left out")
  NULL
} else {
  stop("data/priorset/priorset_tables.rds is not collated yet; the comparators ",
       paste(variant_ids, collapse = ", "), " are read from it", call. = FALSE)
}
if (!is.null(ps)) {
  have <- unique(ps$avg[ps$avg$scenario %in% variant_ids, c("scenario", "rep")])
  want <- pv[pv$scenario %in% variant_ids, ]
  guard_complete(have$scenario, have$rep, stats::setNames(want$n_datasets, want$scenario),
                 partial, "prior-set comparators in data/priorset")
  ps$avg <- ps$avg[ps$avg$scenario %in% variant_ids, ]
  ps$eq <- ps$eq[ps$eq$scenario %in% variant_ids, ]
}

cat("Dispersion of the records (highest-weight equation; negative binomial shape",
    "at the record's median denominator)\n")
print(x$dispersion, row.names = FALSE)
print(x$dispersion_used, row.names = FALSE)
cat("\nCoefficient of variation of the response at the control mean, geo_r3_p70_log",
    "designs (the same under both prior sets)\n")
la <- logaxis_scenarios(design)
cvs <- dplyr::bind_rows(
  la[la$cell %in% c("geo_r3_p70_log", "geo_r3_p70_gam_log", "geo_r3_p70_bin_log"),
     c("scenario", "family", "top", "sigma", "shape", "trials")],
  sc[sc$model_set == "decline" & sc$prior_type == "uninformative",
     c("scenario", "family", "top", "sigma", "shape", "trials", "phi")]
)
cvs$control_cv <- round(families_control_cv(cvs), 3)
print(cvs[, c("scenario", "family", "top", "shape", "control_cv")], row.names = FALSE)

cat("\nEquations of each set fitted, by scenario\n")
if (NROW(x$fits)) {
  x$fits |>
    dplyr::group_by(scenario, prior_type, model_set) |>
    dplyr::summarise(n = dplyr::n(), n_set = dplyr::first(n_set),
                     n_fitted = paste(sort(unique(n_fitted)), collapse = ","),
                     not_fitted = paste(sort(unique(not_fitted)), collapse = " | "),
                     refit_errors = sum(n_refit_errors), .groups = "drop") |>
    as.data.frame() |> print(row.names = FALSE)
}

truth_cols <- c("scenario", "truth_ne", "truth_ec10", "truth_ec50r")
with_truth <- function(t) {
  if (is.null(t) || !NROW(t$avg)) return(NULL)
  dplyr::inner_join(t$avg, dplyr::distinct(t$scenarios[, truth_cols]), by = "scenario")
}
errors <- function(a) {
  dplyr::mutate(a,
    truth = ifelse(is.na(truth_ne), "T2", "T1"),
    e_ne = log(ifelse(ne_p_cens >= 0.5, Inf, ne_q50) / truth_ne),
    e_ec10 = log(ifelse(ec10_p_cens >= 0.5, Inf, ec10_q50) / truth_ec10),
    e_ec50r = log(ifelse(ec50r_p_cens >= 0.5, Inf, ec50r_q50) / truth_ec50r)
  )
}
summ <- function(a, ...) {
  a |>
    dplyr::filter(rule %in% c("none", "p0125", "p20000")) |>
    dplyr::mutate(rule = factor(rule, c("none", "p0125", "p20000"))) |>
    dplyr::group_by(...) |>
    dplyr::summarise(n = dplyr::n(), weight_removed = round(stats::median(weight_removed), 2),
                     ne = pct(stats::median(e_ne)), ec10 = pct(stats::median(e_ec10)),
                     ec50r = pct(stats::median(e_ec50r)), .groups = "drop") |>
    as.data.frame()
}
# The design of a comparator scenario, without truth or prior-set labels.
design_of <- function(s) {
  s <- ifelse(s %in% c("B_T1", "B_T2"), "R15_r2_p70", s)
  sub("_(reg|uninf)$", "", sub("^T[12]_", "", s))
}
comp <- dplyr::bind_rows(with_truth(st), with_truth(ps))
fam_avg <- errors(with_truth(x))

cat("\nPipeline, negative binomial and beta-binomial against the other families of",
    "geo_r3_p70_log, within each prior set\n")
fam_designs <- c("geo_r3_p70_log", "geo_r3_p70_gam_log", "geo_r3_p70_bin_log")
f <- dplyr::bind_rows(
  if (NROW(comp)) comp[design_of(comp$scenario) %in% fam_designs, ],
  fam_avg[fam_avg$scenario %in% sc$scenario[sc$model_set == "decline"], ]
)
if (NROW(f)) {
  f <- errors(f)
  f$design <- design_of(f$scenario)
  print(summ(f, prior_type, truth, route, rule, design), row.names = FALSE)
}
cat("Divergent share by equation, default fits\n")
eq <- x$eq
if (NROW(eq)) {
  eq$design <- design_of(eq$scenario)
  eq |>
    dplyr::filter(route == "primary") |>
    dplyr::group_by(design, prior_type, model) |>
    dplyr::summarise(n = dplyr::n(), median_div = signif(stats::median(div_ratio), 2),
                     fail_p0125 = round(mean(!pass_p0125), 2),
                     above_20 = round(mean(div_ratio > 0.2), 3), .groups = "drop") |>
    as.data.frame() |> print(row.names = FALSE)
}

cat("\nPipeline, the all set against the decline set on the same datasets, within each",
    "prior set\n")
all_sc <- sc[sc$model_set == "all", ]
a <- fam_avg[fam_avg$scenario %in% all_sc$scenario, ]
d <- if (NROW(comp)) errors(comp[comp$scenario %in% all_sc$comparator, ])
if (NROW(a)) {
  a$set <- "all"
  a$design <- design_of(a$scenario)
  a$pair <- a$scenario
  if (NROW(d)) {
    # The decline cells at R15_r2_p70 hold 100 datasets; the all set fits the first 50.
    d <- d[d$rep <= families_n_datasets, ]
    d$set <- "decline"
    d$design <- design_of(d$scenario)
    d$pair <- all_sc$scenario[match(d$scenario, all_sc$comparator)]
  }
  both <- dplyr::bind_rows(a, d)
  print(summ(both, design, prior_type, truth, route, rule, set), row.names = FALSE)
  if (NROW(d)) {
    cat("Paired differences, all minus decline, on the same datasets: medians of the",
        "difference in weight removed and of the difference in log error, times 100\n")
    pr <- dplyr::inner_join(
      dplyr::select(a, pair, rep, route, rule, prior_type, truth, design,
                    wr_all = weight_removed, ne_all = e_ne, ec10_all = e_ec10,
                    ec50r_all = e_ec50r),
      dplyr::select(d, pair, rep, route, rule, wr_dec = weight_removed, ne_dec = e_ne,
                    ec10_dec = e_ec10, ec50r_dec = e_ec50r),
      by = c("pair", "rep", "route", "rule")
    )
    pr |>
      dplyr::filter(rule %in% c("none", "p0125", "p20000")) |>
      dplyr::group_by(design, prior_type, truth, route, rule) |>
      dplyr::summarise(n = dplyr::n(),
                       d_weight_removed = round(stats::median(wr_all - wr_dec), 2),
                       d_ne = round(100 * stats::median(ne_all - ne_dec)),
                       d_ec10 = round(100 * stats::median(ec10_all - ec10_dec)),
                       d_ec50r = round(100 * stats::median(ec50r_all - ec50r_dec)),
                       .groups = "drop") |>
      as.data.frame() |> print(row.names = FALSE)
  }
}
cat("Weight on the hormesis equations under each rule, all set\n")
w <- x$weights
if (NROW(w)) {
  w <- w[w$scenario %in% all_sc$scenario, ]
  w$design <- design_of(w$scenario)
  tot <- w |>
    dplyr::group_by(design, prior_type, scenario, rep, route, rule) |>
    dplyr::summarise(hormesis = sum(wi[hormesis]), .groups = "drop") |>
    dplyr::mutate(truth = ifelse(grepl("^T1_", scenario), "T1", "T2"))
  tot |>
    dplyr::filter(rule %in% c("none", "p0125", "p20000")) |>
    dplyr::group_by(design, prior_type, truth, route, rule) |>
    dplyr::summarise(n = dplyr::n(), median = round(stats::median(hormesis), 3),
                     q25 = round(stats::quantile(hormesis, 0.25), 3),
                     q75 = round(stats::quantile(hormesis, 0.75), 3),
                     above_half = round(mean(hormesis > 0.5), 2), .groups = "drop") |>
    as.data.frame() |> print(row.names = FALSE)
  cat("Median weight of each hormesis equation under rule none, and its divergent",
      "share on that route\n")
  he <- w |>
    dplyr::filter(hormesis, rule == "none") |>
    dplyr::group_by(design, prior_type, route, model) |>
    dplyr::summarise(n = dplyr::n(), median_wi = signif(stats::median(wi), 2),
                     .groups = "drop")
  if (NROW(eq)) {
    dv <- eq |>
      dplyr::filter(scenario %in% all_sc$scenario, model %in% families_hormesis) |>
      dplyr::group_by(design, prior_type, route, model) |>
      dplyr::summarise(median_div = signif(stats::median(div_ratio), 2),
                       fail_p0125 = round(mean(!pass_p0125), 2), .groups = "drop")
    he <- dplyr::left_join(he, dv, by = c("design", "prior_type", "route", "model"))
  }
  print(as.data.frame(he), row.names = FALSE)
}

cat("\nSBC, coverage of the 95% interval, by family and prior set\n")
qty <- c("ec10", "ec50r", "nec", "nsec", "beta", "shape", "phi")
score <- function(dat, bin_by) {
  dat |>
    dplyr::filter(quantity %in% qty) |>
    dplyr::mutate(bin = cut(.data[[bin_by]], part4_div_breaks),
                  quantity = factor(quantity, qty)) |>
    dplyr::group_by(quantity, bin) |>
    dplyr::summarise(n = dplyr::n(), k = sum(rank >= 3 & rank <= 96),
                     chisq_p = signif(part4_chisq_p(rank), 2), .groups = "drop") |>
    dplyr::mutate(cov95 = round(k / n, 3),
                  lo = round(mapply(function(k, n) stats::binom.test(k, n)$conf.int[1], k, n), 3),
                  hi = round(mapply(function(k, n) stats::binom.test(k, n)$conf.int[2], k, n), 3)) |>
    dplyr::select(quantity, bin, n, cov95, lo, hi, chisq_p) |>
    as.data.frame()
}
show <- function(title, dat, bin_by) {
  cat("\n", title, "\n", sep = "")
  for (pt in sort(unique(dat$prior_type))) {
    for (fm in sort(unique(dat$family[dat$prior_type == pt]))) {
      cat("prior set", pt, "- family", fm, "\n")
      print(score(dat[dat$prior_type == pt & dat$family == fm, ], bin_by), row.names = FALSE)
    }
  }
}
if (NROW(x$paired)) {
  pr <- x$paired
  show("First run, default route, by the second run's share (primary summary)",
       pr[pr$route == "primary", ], "div_second")
  show("First run, default route, by its own share", pr[pr$route == "primary", ], "div_own")
  show("Second run, by the first run's default-route share", pr[pr$route == "second", ],
       "div_first")
  show("Second run, by its own share", pr[pr$route == "second", ], "div_own")
}
cat("Share of SBC fits above 20% divergent, by equation and route\n")
if (NROW(x$sbc_diag)) {
  dplyr::bind_rows(x$sbc_diag, x$sbc2_diag) |>
    dplyr::group_by(design, prior_type, model, route) |>
    dplyr::summarise(n = dplyr::n(), median_div = signif(stats::median(div_ratio), 2),
                     above_20 = round(mean(div_ratio > 0.2), 3), .groups = "drop") |>
    as.data.frame() |> print(row.names = FALSE)
}
if (NROW(x$sbc_draws)) {
  cat("SBC fit errors:", sum(x$sbc_draws$fit_error), "of", nrow(x$sbc_draws),
      "first runs,", sum(x$sbc2_draws$fit_error), "of", NROW(x$sbc2_draws),
      "second runs; refit errors", sum(x$sbc_draws$refit_error), "\n")
}
