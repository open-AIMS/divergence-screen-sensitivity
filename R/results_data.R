# Summaries of the collated tables, for the article and for
# analysis/results_figures.R and analysis/example_figures.R. They need the
# files the article's setup chunk sources, and R/betaprior.R.

#' Designs of the model-average arm that level off at 0.70, in figure order
#' @noRd
results_p70 <- c("R15_r2_p70", "R15_r3_p70", "R15_r2_p70_all", "geo_r2_p70_log",
                 "geo_r3_p70_log", "geo_r3_p70_all_log", "geo_r3_p70_gam_log",
                 "geo_r3_p70_bin_log", "geo_r3_p70_bb_log", "geo_r3_p70_nb900_log",
                 "geo_r3_p70_nb_log", "gamlog_r3_p70", "dense_r3_p70", "fine_r3_p70")

#' Designs of the model-average arm that decline to zero, in figure order
#' @noRd
results_full <- c("R15_r2_full", "R15_r3_full", "geo_r3_full_log", "dense_r3_full",
                  "fine_r3_full", "binfull_r1_full_log")

#' The divergence limits, in increasing order, with their labels in percent
#' @noRd
results_limits <- c(zero = "0", p0100 = "0.1", p0125 = "0.125", p0250 = "0.25",
                    p0500 = "0.5", p1000 = "1", p2000 = "2", p5000 = "5", p10000 = "10",
                    p20000 = "20", none = "None")

#' The six equations of the `decline` set with a lower asymptote
#' @noRd
results_lower <- c("nec4param", "ecx4param", "ecxll4", "ecxll5", "ecxwb1", "ecxwb2")

#' Readable names of the designs, for the article's figures and tables
#'
#' A design that levels off and one that declines to zero share a name; the
#' shape of the decline is given separately by `results_decline_of()`.
#' @noRd
results_design_labels <- c(
  R15_r2_p70 = "Uneven, 2 replicates", R15_r3_p70 = "Uneven, 3 replicates",
  R15_r2_p70_all = "Uneven, 2 replicates, all equations",
  geo_r2_p70_log = "Geometric, 2 replicates", geo_r3_p70_log = "Geometric, 3 replicates",
  geo_r3_p70_all_log = "Geometric, 3 replicates, all equations",
  geo_r3_p70_gam_log = "Geometric, 3 replicates, Gamma",
  geo_r3_p70_bin_log = "Geometric, 3 replicates, binomial",
  geo_r3_p70_bb_log = "Geometric, 3 replicates, beta-binomial",
  geo_r3_p70_nb900_log = "Geometric, 3 replicates, negative binomial (low noise)",
  geo_r3_p70_nb_log = "Geometric, 3 replicates, negative binomial (noisy)",
  gamlog_r3_p70 = "Wide, 3 replicates, Gamma", dense_r3_p70 = "Dense, 3 replicates",
  fine_r3_p70 = "Fine, 3 replicates",
  R15_r2_full = "Uneven, 2 replicates", R15_r3_full = "Uneven, 3 replicates",
  geo_r3_full_log = "Geometric, 3 replicates", dense_r3_full = "Dense, 3 replicates",
  fine_r3_full = "Fine, 3 replicates", binfull_r1_full_log = "Geometric, 1 replicate, binomial"
)
stopifnot(setequal(names(results_design_labels), c(results_p70, results_full)))

#' The shape of the true decline at a design
#' @noRd
results_decline_of <- function(design) {
  ifelse(design %in% results_p70, "Partial decline", "Complete decline")
}

#' Readable names of the true curves, the three limits shown and the estimates
#' @noRd
results_curve_labels <- c(T1 = "Threshold curve", T2 = "Smooth curve")
results_rule_labels <- c(none = "No limit", p20000 = "20%", p0125 = "0.125% (default)")
results_est_labels <- c(ne = "N(S)EC", ec10 = "EC10", ec50r = "EC50")

#' Design of a scenario, without its truth or prior-set label
#'
#' Maps Part 2's arm B scenarios to `R15_r2_p70` only where `arm_b` is TRUE.
#' @noRd
results_design_of <- function(s, arm_b = FALSE) {
  if (arm_b) s <- ifelse(s %in% c("B_T1", "B_T2"), "R15_r2_p70", s)
  sub("_(reg|uninf)$", "", sub("^T[12]_", "", s))
}

#' Log ratio of an estimate to the truth
#'
#' A median among censored draws (`p_cens` >= 0.5) is beyond the tested range
#' and gives `Inf`.
#' @noRd
results_error <- function(q, p_cens, truth) log(ifelse(p_cens >= 0.5, Inf, q) / truth)

#' Percentage change from a log ratio
#' @noRd
results_pct <- function(m) 100 * (exp(m) - 1)

#' Add the log errors of the N(S)EC, EC10 and range EC50 to a table of averages
#' @noRd
results_add_errors <- function(a) {
  dplyr::mutate(a,
    e_ne = results_error(ne_q50, ne_p_cens, truth_ne),
    e_ec10 = results_error(ec10_q50, ec10_p_cens, truth_ec10),
    e_ec50r = results_error(ec50r_q50, ec50r_p_cens, truth_ec50r)
  )
}

#' Every simulated model average under every rule and route
#'
#' The stored cells (data/recfit), the dense and fine designs (data/dense),
#' their prior-set variants (data/priorset) and the families and `all` cells
#' (data/families), restricted to `results_p70` and `results_full`.
#' @return One row per dataset, route and rule, with `design`, `truth`, the
#'   true values, the posterior summaries and the log errors `e_ne`, `e_ec10`
#'   and `e_ec50r`.
#' @noRd
results_averages <- function(design) {
  truth_cols <- c("scenario", "truth_ne", "truth_ec10", "truth_ec50r")
  with_truth <- function(t) {
    dplyr::inner_join(t$avg, dplyr::distinct(t$scenarios[, truth_cols]), by = "scenario")
  }
  ps <- read_collated("data/priorset/priorset_tables.rds", design)
  dense <- read_collated("data/dense/dense_tables.rds", design)
  rs <- recfit_scenarios(design)
  stored <- read_stored_cells(design, intersect(ps$scenarios$stored_scenario, rs$scenario))
  pairs <- ps$scenarios[, c("scenario", "stored_scenario", "cell")]
  cell_of <- c(stats::setNames(sub("_(reg|uninf)$", "", pairs$cell), pairs$scenario),
               stats::setNames(sub("_(reg|uninf)$", "", pairs$cell), pairs$stored_scenario))
  fam <- readRDS("data/families/families_tables.rds")
  stopifnot(isFALSE(fam$meta$partial))
  a <- dplyr::bind_rows(
    dplyr::bind_rows(with_truth(stored), with_truth(dense), with_truth(ps)) |>
      dplyr::filter(scenario %in% names(cell_of)) |>
      dplyr::mutate(design = unname(cell_of[scenario])),
    dplyr::mutate(with_truth(fam), design = results_design_of(scenario))
  ) |>
    dplyr::filter(design %in% c(results_p70, results_full)) |>
    dplyr::mutate(truth = ifelse(is.na(truth_ne), "T2", "T1")) |>
    results_add_errors()
  n_ds <- dplyr::count(dplyr::distinct(a, design, truth, prior_type, rep), design)$n
  stopifnot(dplyr::n_distinct(a$design) == 20, all(n_ds %in% c(200, 400)),
            setequal(a$rule, names(results_limits)), setequal(a$route, c("primary", "refit")),
            nrow(a) == sum(n_ds) * length(results_limits) * 2)
  a
}

#' Median weight removed and median errors of each cell
#'
#' A cell is a design under one truth, prior set, route and rule.
#' @param avg The output of `results_averages()`.
#' @return `weight` and the errors `ne`, `ec10` and `ec50r` in percent.
#' @noRd
results_cells <- function(avg) {
  avg |>
    dplyr::group_by(design, truth, prior_type, route, rule) |>
    dplyr::summarise(n = dplyr::n(), weight = 100 * stats::median(weight_removed),
                     ne = results_pct(stats::median(e_ne)),
                     ec10 = results_pct(stats::median(e_ec10)),
                     ec50r = results_pct(stats::median(e_ec50r)), .groups = "drop")
}

#' Each simulated estimate, off by more than a threshold and covered
#'
#' T2 has no threshold, so its N(S)EC is left out.
#' @param avg The output of `results_averages()`.
#' @param off_by The threshold on the ratio to the truth: an estimate above
#'   `off_by` times the truth or below the truth divided by it is off.
#' @return One row per dataset, route, rule and estimate (`est`), with `off`
#'   and `covered` (the 95% interval contains the truth).
#' @noRd
results_estimates <- function(avg, off_by = 1.25) {
  dplyr::bind_rows(lapply(c("ne", "ec10", "ec50r"), function(e) {
    avg |>
      dplyr::filter(e != "ne" | truth == "T1") |>
      dplyr::transmute(design, truth, prior_type, route, rule, rep, est = e,
                       off = abs(.data[[paste0("e_", e)]]) > log(off_by),
                       covered = .data[[paste0(e, "_q025")]] <= .data[[paste0("truth_", e)]] &
                         .data[[paste0("truth_", e)]] <= .data[[paste0(e, "_q975")]])
  }))
}

#' The share of estimates off and covered, by route, estimate and rule
#' @param est The output of `results_estimates()`.
#' @return `off` and `covered` in percent.
#' @noRd
results_by_limit <- function(est) {
  out <- est |>
    dplyr::group_by(route, est, rule) |>
    dplyr::summarise(n = dplyr::n(), off = 100 * mean(off), covered = 100 * mean(covered),
                     .groups = "drop")
  stopifnot(!anyNA(out$off), !anyNA(out$covered))
  out
}

#' Each equation fit of the model-average arm, with its divergent share
#'
#' The dense and fine designs, the stored cells that the log-axis refit did
#' not supersede, their prior-set variants, and the families and `all` cells.
#' @noRd
results_equations <- function(design) {
  rs <- recfit_scenarios(design)
  dense <- read_collated("data/dense/dense_tables.rds", design)
  stored <- read_stored_cells(design, rs$scenario[!rs$superseded])
  ps <- read_collated("data/priorset/priorset_tables.rds", design)
  fam <- readRDS("data/families/families_tables.rds")
  stopifnot(isFALSE(fam$meta$partial))
  dplyr::bind_rows(dense$eq, stored$eq, ps$eq, fam$eq) |>
    dplyr::mutate(design = results_design_of(scenario, arm_b = TRUE))
}

#' The fits of `nec4param` alone, with their errors
#'
#' D1 from Part 2, D1_r3 from data/priorset and the dense design from
#' data/dense, under both prior sets.
#' @noRd
results_single <- function(design) {
  p2 <- read_collated("data/part2/part2_tables.rds", design)
  ps <- read_collated("data/priorset/priorset_tables.rds", design)
  dense <- read_collated("data/dense/dense_tables.rds", design)
  p0125 <- with(divergence_rules(), div_max[rule == "p0125"])
  d1 <- p2$a_fits[grepl("^A_D1_", p2$a_fits$scenario), ]
  d1_truth <- dplyr::bind_rows(lapply(unique(d1$scenario), function(s) {
    t <- part2_truth_all(part2_scenario(design, s))
    data.frame(scenario = s, truth_ne = t[["ne"]], truth_ec10 = t[["ec10"]])
  }))
  cols <- c("scenario", "truth_ne", "truth_ec10")
  dplyr::bind_rows(
    dplyr::inner_join(d1, d1_truth, by = "scenario"),
    dplyr::inner_join(dense$a_eq, dense$a_scenarios[, cols], by = "scenario"),
    dplyr::inner_join(ps$a_eq, ps$a_scenarios[, cols], by = "scenario")
  ) |>
    dplyr::mutate(design = ifelse(grepl("^A_D1_r3_", scenario), "D1_r3",
                                  ifelse(grepl("_D1_", scenario), "D1", "dense")),
                  position = sub(".*_(lo|mid|hi)_k.*", "\\1", scenario),
                  k = as.integer(sub(".*_k(\\d+).*", "\\1", scenario)),
                  e_ne = results_error(ne_q50, ne_p_cens, truth_ne),
                  e_ec10 = results_error(ec10_q50, ec10_p_cens, truth_ec10),
                  fail_p0125 = !passes_rule(dplyr::pick(div_ratio, max_rhat, min_ess), p0125))
}

#' SBC ranks of the first and second runs, with both runs' divergent shares
#'
#' The Gaussian, Gamma and binomial cells (data/sbc2) and, where `families` is
#' TRUE, the negative binomial and beta-binomial cells (data/families).
#' @noRd
results_sbc <- function(families = FALSE) {
  if (!families) return(readRDS("data/sbc2/sbc2_tables.rds")$paired)
  fx <- readRDS("data/families/families_tables.rds")
  stopifnot(isFALSE(fx$meta$partial))
  fx$paired
}

#' Coverage of the 95% interval of the first runs' ranks, by a grouping
#'
#' A rank of 3 to 96 of 0 to 99 is inside the interval. Intervals are
#' Clopper-Pearson.
#' @param dat Ranks from `results_sbc()`, already binned.
#' @param ... Grouping columns.
#' @noRd
results_coverage <- function(dat, ...) {
  dat |>
    dplyr::group_by(...) |>
    dplyr::summarise(n = dplyr::n(), k = sum(rank >= 3 & rank <= 96), .groups = "drop") |>
    dplyr::mutate(cov = 100 * k / n,
                  lo = 100 * stats::qbeta(0.025, k, n - k + 1),
                  hi = 100 * stats::qbeta(0.975, k + 1, n - k))
}

#' SBC coverage of the EC10 and range EC50 in bands between the limits
#'
#' Each band holds the first runs whose second run's divergent share is above
#' the next lower limit and no greater than this one; "none" holds those above
#' 20%.
#' @param pr The output of `results_sbc()`.
#' @noRd
results_sbc_by_limit <- function(pr) {
  lim_breaks <- c(-Inf, 0, 0.001, 0.00125, 0.0025, 0.005, 0.01, 0.02, 0.05, 0.1, 0.2, Inf)
  pr |>
    dplyr::filter(route == "primary", quantity %in% c("ec10", "ec50r")) |>
    dplyr::mutate(rule = factor(cut(div_second, lim_breaks), labels = names(results_limits)),
                  series = c(ec10 = "EC10", ec50r = "Range EC50")[quantity]) |>
    results_coverage(prior_type, series, rule) |>
    dplyr::rename(value = cov)
}

#' The model averages under the derived priors on `beta` and their comparators
#'
#' Each derived-prior scenario with the stored scenario fitted to the same
#' datasets under normal(0, 5), limited to the datasets the derived priors
#' used.
#' @return The averages with their errors, `design`, `truth` and `prior`.
#' @noRd
results_betaprior <- function(design) {
  x <- readRDS("data/betaprior/betaprior_tables.rds")
  stopifnot(isFALSE(x$meta$partial))
  sc <- x$scenarios
  n_used <- max(sc$n_datasets)
  st <- read_stored_cells(design, intersect(sc$comparator, recfit_scenarios(design)$scenario))
  variant_ids <- intersect(sc$comparator, priorset_scenarios(design)$scenario)
  ps <- read_collated("data/priorset/priorset_tables.rds", design)
  keep <- function(t, ids) {
    list(scenarios = t$scenarios[t$scenarios$scenario %in% ids, ],
         avg = t$avg[t$avg$scenario %in% ids & t$avg$rep <= n_used, ])
  }
  ps <- keep(ps, variant_ids)
  have <- unique(ps$avg[, c("scenario", "rep")])
  guard_complete(have$scenario, have$rep,
                 stats::setNames(rep(n_used, length(variant_ids)), variant_ids), FALSE,
                 "prior-set comparators in data/priorset")
  st <- keep(st, sc$comparator)
  lab <- dplyr::bind_rows(
    data.frame(scenario = sc$scenario, design = sc$base_cell, prior = sc$level),
    data.frame(scenario = sc$comparator, design = sc$base_cell, prior = "normal(0, 5)")
  ) |> dplyr::distinct()
  lab$truth <- ifelse(grepl("^T1_", lab$scenario), "T1", "T2")
  lab$prior <- factor(lab$prior, c("normal(0, 5)", names(betaprior_levels)))
  truth_cols <- c("scenario", "truth_ne", "truth_ec10", "truth_ec50r")
  with_truth <- function(t) {
    dplyr::inner_join(t$avg, dplyr::distinct(t$scenarios[, truth_cols]), by = "scenario")
  }
  dplyr::bind_rows(with_truth(x), with_truth(st), with_truth(ps)) |>
    results_add_errors() |>
    dplyr::inner_join(lab, by = "scenario")
}

#' The records' model averages under their own prior set
#' @return Every rule and route, with `family`.
#' @noRd
results_records <- function() {
  rx <- readRDS("data/records/records_tables.rds")
  own <- readRDS("data/part3/designs.rds")$designs[, c("anon_id", "prior_type", "family")]
  names(own)[2] <- "own_set"
  out <- rx$avg |>
    dplyr::inner_join(own, by = "anon_id") |>
    dplyr::filter(prior_type == own_set)
  stopifnot(nrow(out) == 51 * length(results_limits) * 2,
            all(out$status %in% c("ok", "single")))
  out
}

#' Whether each record's estimate changed from its value under rule none
#'
#' A change of more than `by` is a ratio to the estimate under rule none above
#' `1 + by` or below `1 / (1 + by)`.
#' @param rec The output of `results_records()`.
#' @return One row per record, route, rule and estimate (`est`).
#' @noRd
results_records_changed <- function(rec, by = 0.1) {
  rec |>
    dplyr::group_by(anon_id, route) |>
    dplyr::mutate(dplyr::across(c(ne_q50, ec10_q50, ec50r_q50),
                                ~ abs(log(.x / .x[rule == "none"])) > log(1 + by))) |>
    dplyr::ungroup() |>
    tidyr::pivot_longer(c(ne_q50, ec10_q50, ec50r_q50), names_to = "est",
                        values_to = "changed") |>
    dplyr::mutate(est = sub("_q50$", "", est))
}

#' The model averages with pseudo-BMA and with stacking weights
#' @return Median weight removed and median errors by cell, truth, rule,
#'   route and weighting method.
#' @noRd
results_stacking <- function() {
  st <- readRDS("data/stacking/stacking_tables.rds")
  st$avg |>
    dplyr::inner_join(st$scenarios, by = "scenario") |>
    dplyr::group_by(cell, truth, route, rule, method) |>
    dplyr::summarise(
      n = dplyr::n(),
      weight = 100 * stats::median(weight_removed),
      ne = results_pct(stats::median(results_error(ne_q50, ne_p_cens, truth_ne), na.rm = TRUE)),
      ec10 = results_pct(stats::median(results_error(ec10_q50, ec10_p_cens, truth_ec10),
                                       na.rm = TRUE)),
      ec50r = results_pct(stats::median(results_error(ec50r_q50, ec50r_p_cens, truth_ec50r),
                                        na.rm = TRUE)),
      .groups = "drop"
    )
}

#' Each record refit against the reanalysis's fit of the same equation
#'
#' Equations under the record's own prior set on the default route, against
#' the reanalysis's fits as Part 1 tabulated them (data/part1).
#' @return One row per equation fitted in both, with `differ` (the NEC or
#'   NSEC, EC10 or EC50 more than 10% apart, as a ratio) and `converged` (both
#'   fits with Rhat at most 1.01, ESS at least 400 and no divergent
#'   transitions).
#' @noRd
results_records_agreement <- function() {
  rx <- readRDS("data/records/records_tables.rds")
  own <- rx$runs[rx$runs$same_set, c("anon_id", "prior_type")]
  p1 <- dplyr::bind_rows(lapply(file.path("data/part1", paste0(unique(own$anon_id), ".rds")),
                                function(f) readRDS(f)$eq))
  cols <- c("anon_id", "model", "n_div", "max_rhat", "min_ess", "ne_q50", "ec10_q50", "ec50_q50")
  m <- merge(merge(rx$eq[rx$eq$route == "primary", ], own)[, cols],
             p1[p1$route == "primary", cols], by = c("anon_id", "model"),
             suffixes = c("_new", "_p1"))
  for (e in c("ne", "ec10", "ec50")) {
    m[[paste0("lr_", e)]] <- abs(log(m[[paste0(e, "_q50_new")]] / m[[paste0(e, "_q50_p1")]]))
  }
  stopifnot(!anyNA(m[, c("lr_ne", "lr_ec10", "lr_ec50")]))
  m$differ <- pmax(m$lr_ne, m$lr_ec10, m$lr_ec50) > log(1.1)
  m$converged <- with(m, max_rhat_new <= 1.01 & min_ess_new >= 400 & n_div_new == 0 &
                        max_rhat_p1 <= 1.01 & min_ess_p1 >= 400 & n_div_p1 == 0)
  m
}
