# Results of the betaprior analysis from the collated tables, each level of
# the derived prior against normal(0, 5) on the same datasets (plan section 5).
#
#   Rscript analysis/betaprior_check.R [<tables file>] [--partial]
#
# Prints
# - the derived prior on `beta` of each equation, design and level, the
#   position of each scenario's true `beta` in it with the prior mass above
#   it and the width of its decline, and the equations that keep their
#   priors;
# - pipeline: the divergent share of each equation and its median weight
#   under rule none; median weight removed and median errors (NEC first)
#   under rules none, p0125 and p20000 on both routes; and the paired
#   differences from normal(0, 5) on the same datasets; for T1, the NEC (or
#   NSEC) error of each equation and its paired change; and the share of
#   datasets in which an equation with a lower asymptote passes p0125;
# - SBC: coverage of the 95% interval of `beta`, the EC10, the range EC50,
#   the NEC and the NSEC, first run's default route by the second run's
#   divergent share (the primary summary of plan section 3) and by its own,
#   with Clopper-Pearson 95% intervals, and over all first runs; the share
#   of fits above 20% divergent; the same share among the normal(0, 5)
#   first runs whose true `beta` lies inside each derived prior's 95%
#   interval; and fit errors;
# - where data/betaprior/betaprior_beta.rds exists, the posterior of `beta`
#   in the pipeline fits: for the equation of each truth, its quantiles
#   against the truth and the prior; for T1, the correlation of `beta` and
#   `nec` over the draws of `nec4param`; and the paired change in the
#   posterior median of `beta` of each lower-asymptote equation that
#   receives the derived prior; and, for T1, where the posterior of `nec`
#   lies in the gap between tested concentrations that holds the true
#   threshold, beside Part 2's arm A (`nec4param` alone at R15's levels with
#   the threshold at the start, middle or 0.9 of that gap).
# The normal(0, 5) comparators are the stored cells of geo_r3_p70_log
# (`read_stored_cells()`, data/recfit), the default-set variants of
# R15_r2_p70 in data/priorset (datasets 1-50), and the paired SBC runs of
# the log-axis cells in data/sbc2. Without these tables, or with a table
# collated with `--partial`, the script stops unless `--partial` (pilots only)
# is given. Errors are medians of log(estimate / truth), printed as
# 100 * (exp - 1); a median with p_cens >= 0.5 is beyond the tested range.
# SBC coverage is of the 95% interval (rank 3 to 96 of 0 to 99, 0.94
# expected), with a chi-square test on 10 rank bins where a group has at
# least 50 ranks.
args <- commandArgs(trailingOnly = TRUE)
partial <- "--partial" %in% args
args <- args[args != "--partial"]
for (f in c("R/simulate.R", "R/rules.R", "R/part2_average.R", "R/part3_sim.R",
            "R/part4_sim.R", "R/part4_sbc.R", "R/part4_score.R", "R/part5_sbc.R",
            "R/logaxis.R", "R/dense.R", "R/priorset.R", "R/sbc2.R", "R/guard.R",
            "R/recfit.R", "R/families.R", "R/betaprior.R", "R/stacking.R")) {
  source(f)
}
design <- part2_read_design("data/part2/design.rds")
x <- readRDS(if (length(args)) args[1] else "data/betaprior/betaprior_tables.rds")
if (!isFALSE(x$meta$partial) && !partial) {
  stop("the tables were collated with --partial; run with --partial to read them",
       call. = FALSE)
}
pct <- function(m) round(100 * (exp(m) - 1))
options(width = 180)
sc <- x$scenarios
n_used <- max(sc$n_datasets)
st <- read_stored_cells(design, intersect(sc$comparator, recfit_scenarios(design)$scenario),
                        partial)
variant_ids <- intersect(sc$comparator, priorset_scenarios(design)$scenario)
ps <- if (file.exists("data/priorset/priorset_tables.rds")) {
  read_collated("data/priorset/priorset_tables.rds", design)
} else if (partial) {
  message("not collated yet: data/priorset/priorset_tables.rds; its variants are left out")
  NULL
} else {
  stop("data/priorset/priorset_tables.rds is not collated yet; the comparators ",
       paste(variant_ids, collapse = ", "), " are read from it", call. = FALSE)
}
keep <- function(t, ids) {
  if (is.null(t)) return(NULL)
  list(scenarios = t$scenarios[t$scenarios$scenario %in% ids, ],
       avg = t$avg[t$avg$scenario %in% ids & t$avg$rep <= n_used, ],
       eq = t$eq[t$eq$scenario %in% ids & t$eq$rep <= n_used, ])
}
ps <- keep(ps, variant_ids)
if (!is.null(ps)) {
  have <- unique(ps$avg[, c("scenario", "rep")])
  guard_complete(have$scenario, have$rep, stats::setNames(rep(n_used, length(variant_ids)),
                                                          variant_ids),
                 partial, "prior-set comparators in data/priorset")
}
st <- keep(st, sc$comparator)
# Labels: the design, the truth and the prior on `beta` of each scenario.
lab <- dplyr::bind_rows(
  data.frame(scenario = sc$scenario, design = sc$base_cell, prior = sc$level),
  data.frame(scenario = sc$comparator, design = sc$base_cell, prior = "normal(0, 5)")
) |> dplyr::distinct()
lab$truth <- ifelse(grepl("^T1_", lab$scenario), "T1", "T2")
lab$prior <- factor(lab$prior, c("normal(0, 5)", names(betaprior_levels)))
label <- function(d) dplyr::inner_join(d, lab, by = "scenario")

cat("Derived priors on beta, by design and level\n")
print(x$beta_priors[, c("design", "level", "equation", "K", "mean", "sd", "w_lo", "w_hi",
                        "gap_min", "range")], row.names = FALSE, digits = 4)
cat("True beta of each scenario's curve, on its fitted axis, against the derived prior of its",
    "equation (z = (beta - mean) / sd), the mass of the derived prior and of normal(0, 5)",
    "above it, and the width of the true decline from 90% to 10% (K * exp(-beta))\n")
tb <- merge(unique(sc[, c("base_cell", "level", "truth_model", "beta")]),
            x$beta_priors[, c("design", "level", "equation", "mean", "sd", "K", "gap_min")],
            by.x = c("base_cell", "level", "truth_model"), by.y = c("design", "level", "equation"))
tb$z <- round((tb$beta - tb$mean) / tb$sd, 2)
tb$inside_95 <- abs(tb$z) <= stats::qnorm(0.975)
tb$mass_above <- round(1 - stats::pnorm(tb$z), 3)
tb$mass_above_default <- round(1 - stats::pnorm(tb$beta, 0, 5), 3)
tb$width <- round(tb$K * exp(-tb$beta), 3)
print(tb, row.names = FALSE, digits = 4)
cat("Equations of the decline set that keep their priors:",
    paste(x$unchanged, collapse = ", "), "\n")
if (NROW(x$datasets)) {
  cat("Datasets identical to the comparator's:", sum(x$datasets$stored_match, na.rm = TRUE),
      "of", nrow(x$datasets), "; unchanged equations fitted as the comparator fitted them:",
      sum(x$datasets$comparator_match == "match"), "of", nrow(x$datasets), "\n")
}

truth_cols <- c("scenario", "truth_ne", "truth_ec10", "truth_ec50r")
with_truth <- function(t) {
  if (is.null(t) || !NROW(t$avg)) return(NULL)
  dplyr::inner_join(t$avg, dplyr::distinct(t$scenarios[, truth_cols]), by = "scenario")
}
errors <- function(a) {
  dplyr::mutate(a,
    e_ne = log(ifelse(ne_p_cens >= 0.5, Inf, ne_q50) / truth_ne),
    e_ec10 = log(ifelse(ec10_p_cens >= 0.5, Inf, ec10_q50) / truth_ec10),
    e_ec50r = log(ifelse(ec50r_p_cens >= 0.5, Inf, ec50r_q50) / truth_ec50r)
  )
}
avg <- dplyr::bind_rows(with_truth(x), with_truth(st), with_truth(ps))
eq <- dplyr::bind_rows(x$eq, st$eq, ps$eq)

cat("\nPipeline, divergent share and median weight of each equation under rule none,",
    "default fits\n")
if (NROW(eq)) {
  label(eq) |>
    dplyr::filter(route == "primary") |>
    dplyr::group_by(design, truth, model, prior) |>
    dplyr::summarise(n = dplyr::n(), median_div = signif(stats::median(div_ratio), 2),
                     fail_p0125 = round(mean(!pass_p0125), 2),
                     above_20 = round(mean(div_ratio > 0.2), 3),
                     median_wi = signif(stats::median(wi_full), 2), .groups = "drop") |>
    as.data.frame() |> print(row.names = FALSE)
}

cat("\nPipeline, median weight removed and median errors\n")
if (NROW(avg)) {
  a <- label(errors(avg)) |>
    dplyr::filter(rule %in% c("none", "p0125", "p20000")) |>
    dplyr::mutate(rule = factor(rule, c("none", "p0125", "p20000")))
  a |>
    dplyr::group_by(design, truth, route, rule, prior) |>
    dplyr::summarise(n = dplyr::n(), weight_removed = round(stats::median(weight_removed), 2),
                     ne = pct(stats::median(e_ne)), ec10 = pct(stats::median(e_ec10)),
                     ec50r = pct(stats::median(e_ec50r)), .groups = "drop") |>
    as.data.frame() |> print(row.names = FALSE)
  cat("Paired differences, each level minus normal(0, 5), on the same datasets: medians of",
      "the difference in weight removed and of the difference in log error, times 100",
      "(log units, not percentages)\n")
  b <- a[a$prior != "normal(0, 5)", ]
  b$comparator <- sc$comparator[match(b$scenario, sc$scenario)]
  d <- dplyr::select(a[a$prior == "normal(0, 5)", ], comparator = scenario, rep, route, rule,
                     wr0 = weight_removed, ne0 = e_ne, ec100 = e_ec10, ec50r0 = e_ec50r)
  dplyr::inner_join(b, d, by = c("comparator", "rep", "route", "rule")) |>
    dplyr::group_by(design, truth, route, rule, prior) |>
    dplyr::summarise(n = dplyr::n(),
                     d_weight_removed = round(stats::median(weight_removed - wr0), 2),
                     d_ne = round(100 * stats::median(e_ne - ne0)),
                     d_ec10 = round(100 * stats::median(e_ec10 - ec100)),
                     d_ec50r = round(100 * stats::median(e_ec50r - ec50r0)),
                     .groups = "drop") |>
    as.data.frame() |> print(row.names = FALSE)
}

if (NROW(eq)) {
  cat("\nPipeline, T1, primary route: median NEC error of each equation (the NSEC where the",
      "equation has no threshold), its paired change from normal(0, 5) in log units times 100,",
      "the share of datasets in which it is lower, and the median weight\n")
  tn <- lapply(Filter(Negate(is.null), list(x, st, ps)),
               function(t) t$scenarios[, c("scenario", "truth_ne")])
  e1 <- label(eq) |>
    dplyr::filter(route == "primary", truth == "T1",
                  model %in% c(stacking_lower, "nec3param", "ecxexp")) |>
    dplyr::inner_join(dplyr::distinct(dplyr::bind_rows(tn)), by = "scenario") |>
    dplyr::mutate(err = log(ifelse(ne_p_cens >= 0.5, Inf, ne_q50) / truth_ne))
  e1$comparator <- dplyr::coalesce(sc$comparator[match(e1$scenario, sc$scenario)], e1$scenario)
  e0 <- dplyr::select(e1[e1$prior == "normal(0, 5)", ], comparator, rep, model, err0 = err)
  dplyr::inner_join(e1, e0, by = c("comparator", "rep", "model")) |>
    dplyr::group_by(design, model, prior) |>
    dplyr::summarise(n = dplyr::n(), error = pct(stats::median(err)),
                     d_error = round(100 * stats::median(err - err0)),
                     share_lower = round(mean(err < err0), 2),
                     median_wi = signif(stats::median(wi_full), 2), .groups = "drop") |>
    dplyr::mutate(d_error = ifelse(prior == "normal(0, 5)", NA, d_error),
                  share_lower = ifelse(prior == "normal(0, 5)", NA, share_lower)) |>
    as.data.frame() |> print(row.names = FALSE)

  cat("\nPipeline, primary route: share of datasets in which at least one equation with a",
      "lower asymptote passes rule p0125, and the median weight, before screening, of those",
      "that pass\n")
  label(eq) |>
    dplyr::filter(route == "primary", model %in% stacking_lower) |>
    dplyr::mutate(pass = pass_p0125 & pass_none) |>
    dplyr::group_by(design, truth, prior, scenario, rep) |>
    dplyr::summarise(any_pass = any(pass), w_pass = sum(wi_full[pass]), .groups = "drop") |>
    dplyr::group_by(design, truth, prior) |>
    dplyr::summarise(n = dplyr::n(), share_any_passes = round(mean(any_pass), 2),
                     median_w_passing = round(stats::median(w_pass), 2), .groups = "drop") |>
    as.data.frame() |> print(row.names = FALSE)
}

cat("\nSBC, coverage of the 95% interval, by equation and prior on beta\n")
qty <- c("beta", "ec10", "ec50r", "nec", "nsec")
s2 <- if (file.exists("data/sbc2/sbc2_tables.rds")) {
  readRDS("data/sbc2/sbc2_tables.rds")$paired
} else if (partial) {
  message("not collated yet: data/sbc2/sbc2_tables.rds; the normal(0, 5) cells are left out")
  NULL
} else {
  stop("data/sbc2/sbc2_tables.rds is not collated yet; the normal(0, 5) cells are read ",
       "from it", call. = FALSE)
}
cells <- betaprior_sbc_cells()
pr <- dplyr::bind_rows(
  if (NROW(x$paired)) {
    dplyr::mutate(x$paired, prior = level)
  },
  if (NROW(s2)) {
    s2[s2$cell %in% cells$comparator, ] |> dplyr::mutate(prior = "normal(0, 5)")
  }
)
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
  for (eq_ in betaprior_sbc_equations) {
    for (p in c("normal(0, 5)", names(betaprior_levels))) {
      d <- dat[dat$equation == eq_ & dat$prior == p, ]
      if (!NROW(d)) next
      cat(eq_, "- prior on beta", p, "\n")
      print(score(d, bin_by), row.names = FALSE)
    }
  }
}
if (NROW(pr)) {
  show("First run, default route, by the second run's share (primary summary)",
       pr[pr$route == "primary", ], "div_second")
  show("First run, default route, by its own share", pr[pr$route == "primary", ], "div_own")
  cat("\nFirst run, default route, all runs\n")
  pr[pr$route == "primary" & pr$quantity %in% qty, ] |>
    dplyr::group_by(equation, prior, quantity) |>
    dplyr::summarise(n = dplyr::n(), cov95 = round(mean(rank >= 3 & rank <= 96), 3),
                     .groups = "drop") |>
    tidyr::pivot_wider(names_from = quantity, values_from = cov95) |>
    as.data.frame() |> print(row.names = FALSE)
}
cat("\nShare of SBC fits above 20% divergent, by equation, prior on beta and route\n")
if (NROW(x$sbc_diag)) {
  dplyr::bind_rows(x$sbc_diag, x$sbc2_diag) |>
    dplyr::mutate(prior = cells$level[match(cell, cells$cell)]) |>
    dplyr::bind_rows(
      if (NROW(s2)) {
        s2[s2$cell %in% cells$comparator & s2$quantity == "beta", ] |>
          dplyr::transmute(model = equation, route, div_ratio = div_own,
                           prior = "normal(0, 5)")
      }
    ) |>
    dplyr::group_by(model, prior, route) |>
    dplyr::summarise(n = dplyr::n(), median_div = signif(stats::median(div_ratio), 2),
                     above_20 = round(mean(div_ratio > 0.2), 3), .groups = "drop") |>
    as.data.frame() |> print(row.names = FALSE)
}
# The derived-prior cells draw their truths from the derived prior, so this
# table separates the effect of the fitting prior from that of the truths.
cat("\nShare of first runs above 20% divergent (default route): normal(0, 5) runs whose true",
    "beta lies inside or outside the derived prior's 95% interval, and the derived prior's",
    "own runs\n")
if (NROW(s2) && NROW(x$sbc_diag)) {
  truth <- readRDS("data/logaxis/logaxis_tables.rds")$sbc_draws
  truth <- truth[truth$cell %in% cells$comparator & truth$prior_type == "uninformative",
                 c("cell", "i", "beta")]
  first <- unique(s2[s2$cell %in% cells$comparator & s2$route == "primary",
                     c("cell", "equation", "i", "div_first")])
  first <- merge(first, truth, by = c("cell", "i"))
  if (anyNA(first$beta) || nrow(first) != sum(s2$cell %in% cells$comparator &
                                              s2$route == "primary" & s2$quantity == "beta")) {
    stop("the normal(0, 5) first runs do not match the log-axis truths one to one", call. = FALSE)
  }
  own <- x$sbc_diag[x$sbc_diag$route == "primary", ]
  own$level <- cells$level[match(own$cell, cells$cell)]
  bp_geo <- x$beta_priors[x$beta_priors$design == "geo_r3_p70_log", ]
  rows <- list()
  for (k in seq_len(nrow(cells))) {
    b <- bp_geo[bp_geo$equation == cells$equation[k] & bp_geo$level == cells$level[k], ]
    f <- first[first$equation == cells$equation[k], ]
    lim <- b$mean + c(-1, 1) * stats::qnorm(0.975) * b$sd
    inside <- f$beta >= lim[1] & f$beta <= lim[2]
    o <- own$div_ratio[own$cell == cells$cell[k]]
    rows[[k]] <- data.frame(equation = cells$equation[k], level = cells$level[k],
                            n_inside = sum(inside),
                            above_20_inside = round(mean(f$div_first[inside] > 0.2), 3),
                            n_outside = sum(!inside),
                            above_20_outside = round(mean(f$div_first[!inside] > 0.2), 3),
                            n_derived = length(o), above_20_derived = round(mean(o > 0.2), 3))
  }
  print(do.call(rbind, rows), row.names = FALSE)
}
if (NROW(x$sbc_draws)) {
  cat("SBC fit errors:", sum(x$sbc_draws$fit_error), "of", nrow(x$sbc_draws),
      "first runs,", sum(x$sbc2_draws$fit_error), "of", NROW(x$sbc2_draws),
      "second runs; refit errors", sum(x$sbc_draws$refit_error), "\n")
}

bb_file <- "data/betaprior/betaprior_beta.rds"
if (file.exists(bb_file)) {
  bb <- label(readRDS(bb_file)$post)
  bb$prior <- as.character(bb$prior)
  tr <- dplyr::distinct(sc[, c("base_cell", "truth_model", "beta")])
  tr <- data.frame(design = tr$base_cell, model = tr$truth_model, true_beta = tr$beta,
                   truth = ifelse(tr$truth_model == "nec4param", "T1", "T2"))
  pq <- data.frame(design = x$beta_priors$design, prior = x$beta_priors$level,
                   model = x$beta_priors$equation, mean = x$beta_priors$mean,
                   sd = x$beta_priors$sd)
  cat("\nPosterior of beta in the pipeline fits (primary, fitted axis), equation of each truth:",
      "medians over datasets of its 5%, 50% and 95% quantiles, the prior's 5% and 95%",
      "quantiles, the share of datasets whose 90% interval includes the true beta, the",
      "share whose median is below it, and the median 95% quantile expected if the",
      "posterior were the prior cut off below a limit (q95_cut, from each fit's 5% quantile)\n")
  t1 <- dplyr::inner_join(bb, tr, by = c("design", "truth", "model"))
  t1 <- dplyr::left_join(t1, pq, by = c("design", "prior", "model"))
  t1$mean[t1$prior == "normal(0, 5)"] <- 0
  t1$sd[t1$prior == "normal(0, 5)"] <- 5
  # Under a prior cut off below at L, F(q05) = F(L) + 0.05 (1 - F(L)), which
  # gives F(L) and then q95.
  f_cut <- pmax(0, (stats::pnorm(t1$beta_q05, t1$mean, t1$sd) - 0.05) / 0.95)
  t1$q95_cut <- stats::qnorm(f_cut + 0.95 * (1 - f_cut), t1$mean, t1$sd)
  t1 |>
    dplyr::group_by(design, truth, model, prior) |>
    dplyr::summarise(n = dplyr::n(), true_beta = round(true_beta[1], 2),
                     prior_q05 = round(mean[1] - stats::qnorm(0.95) * sd[1], 2),
                     prior_q95 = round(mean[1] + stats::qnorm(0.95) * sd[1], 2),
                     q05 = round(stats::median(beta_q05), 2),
                     q50 = round(stats::median(beta_q50), 2),
                     q95 = round(stats::median(beta_q95), 2),
                     q95_cut = round(stats::median(q95_cut), 2),
                     inside_90 = round(mean(beta_q05 <= true_beta & true_beta <= beta_q95), 2),
                     below = round(mean(beta_q50 < true_beta), 2), .groups = "drop") |>
    as.data.frame() |> print(row.names = FALSE)

  cat("\nT1, nec4param: median and range over datasets of the Spearman correlation of beta",
      "and nec over the draws of each fit\n")
  bb[bb$truth == "T1" & bb$model == "nec4param", ] |>
    dplyr::group_by(design, prior) |>
    dplyr::summarise(n = dplyr::n(), n_positive = sum(cor_beta_nec > 0),
                     median_cor = round(stats::median(cor_beta_nec), 2),
                     min_cor = round(min(cor_beta_nec), 2),
                     max_cor = round(max(cor_beta_nec), 2), .groups = "drop") |>
    as.data.frame() |> print(row.names = FALSE)

  cat("\nPaired with normal(0, 5) on the same dataset: median change in the posterior",
      "median of beta of each lower-asymptote equation that receives the derived prior, the",
      "share of datasets in which it is lower, and for nec4param the Spearman correlation over",
      "datasets of that change with the change in the posterior median of nec\n")
  eqs <- intersect(stacking_lower, names(betaprior_width))
  b1 <- bb[bb$model %in% eqs, ]
  b1$comparator <- dplyr::coalesce(sc$comparator[match(b1$scenario, sc$scenario)], b1$scenario)
  b0 <- dplyr::select(b1[b1$prior == "normal(0, 5)", ], comparator, rep, model,
                      beta0 = beta_q50, nec0 = nec_q50)
  dplyr::inner_join(b1[b1$prior != "normal(0, 5)", ], b0, by = c("comparator", "rep", "model")) |>
    dplyr::group_by(design, truth, model, prior) |>
    dplyr::summarise(n = dplyr::n(), d_beta = round(stats::median(beta_q50 - beta0), 2),
                     share_lower = round(mean(beta_q50 < beta0), 2),
                     cor_d_beta_d_nec = if (all(is.na(nec_q50))) NA_real_ else
                       round(stats::cor(beta_q50 - beta0, nec_q50 - nec0, method = "spearman"), 2),
                     .groups = "drop") |>
    as.data.frame() |> print(row.names = FALSE)

  cat("\nT1, nec4param: position of the posterior of nec in the gap between tested",
      "concentrations that holds the true threshold (0 at its start, 1 at its end, on the",
      "fitted axis), medians over datasets of the 5%, 50% and 95% quantiles\n")
  gp <- do.call(rbind, lapply(split(sc[sc$truth_model == "nec4param", ], ~base_cell), function(r) {
    lv <- sort(unique(part3_levels(design, r$levels[1])))
    g <- c(max(lv[lv <= r$truth_ne[1]]), min(lv[lv > r$truth_ne[1]]))
    if (identical(r$x_fit[1], "log1p")) g <- log1p(g / r$offset[1])
    data.frame(design = r$base_cell[1], lo = g[1], hi = g[2],
               truth_position = (r$nec[1] - g[1]) / (g[2] - g[1]))
  }))
  n4 <- dplyr::inner_join(bb[bb$truth == "T1" & bb$model == "nec4param", ], gp, by = "design")
  at <- function(v) (v - n4$lo) / (n4$hi - n4$lo)
  n4$p05 <- at(n4$nec_q05)
  n4$p50 <- at(n4$nec_q50)
  n4$p95 <- at(n4$nec_q95)
  n4 |>
    dplyr::group_by(design, prior) |>
    dplyr::summarise(n = dplyr::n(), truth_position = round(truth_position[1], 2),
                     p05 = round(stats::median(p05), 2), p50 = round(stats::median(p50), 2),
                     p95 = round(stats::median(p95), 2), .groups = "drop") |>
    as.data.frame() |> print(row.names = FALSE)

  cat("\nPart 2 arm A (data/part2/part2_tables.rds): nec4param alone at R15's levels (D1),",
      "primary fits, median NEC error by the position of the true threshold in the gap",
      "(lo at its start, mid, hi at 0.9 of it) and steepness k; R15's T1 truth has k =",
      round(exp(design$truth$nec4param[["beta"]]) * diff(sort(design$levels[design$levels > 0])[1:2]), 1),
      "\n")
  p2 <- readRDS("data/part2/part2_tables.rds")
  af <- dplyr::inner_join(p2$a_fits[p2$a_fits$model == "nec4param" & p2$a_fits$stage == "primary", ],
                          p2$scenarios[, c("scenario", "design", "pos", "k", "truth_ne")],
                          by = "scenario")
  af[af$design == "D1", ] |>
    dplyr::mutate(err = log(ifelse(ne_p_cens >= 0.5, Inf, ne_q50) / truth_ne),
                  pos = factor(pos, c("lo", "mid", "hi"))) |>
    dplyr::group_by(pos, k) |>
    dplyr::summarise(n = dplyr::n(), truth_ne = truth_ne[1], ne_median = signif(stats::median(ne_q50), 3),
                     error = pct(stats::median(err)), .groups = "drop") |>
    as.data.frame() |> print(row.names = FALSE)
}
