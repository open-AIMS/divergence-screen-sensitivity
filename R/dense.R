# The dense design: a control and ten concentrations in a geometric series
# ending at 1, three observations at each, fitted on the axis that
# fit_axis() chooses (log1p). It is run in three arms: nec4param alone (the
# analogue of Part 2's D1), the decline set through the Part 3 pipeline, and
# the SBC of Part 4's seven equations. The fine design, a finer series of 14
# concentrations, is run in the model-average arm only. Builds on
# R/part3_sim.R, R/part3_run.R, R/part5_sbc.R and R/logaxis.R.

#' Ratio of the dense series
#'
#' The middle of the ratios between 1.5 and 1.7 that put the most levels inside
#' the 10-90% declines of the four truths; `dense_derivation()` records the
#' search. Changing it changes every truth, prior and dataset of the design.
#' @noRd
dense_ratio <- 1.565

#' Positive concentrations of the dense design, and its replication
#' @noRd
dense_n_conc <- 10L
dense_n_rep <- 3L

#' Ratio and positive concentrations of the fine series
#'
#' The middle of the ratios below 1.18 that put three levels inside the
#' 10-90% decline of each T1 truth; `fine_derivation()` records the search and
#' stops if this value is no longer that middle. Changing it changes every
#' truth, prior and dataset of the design.
#' @noRd
fine_ratio <- 1.16225
fine_n_conc <- 14L

#' Positive levels of a geometric series ending at 1
#' @noRd
dense_levels <- function(ratio = dense_ratio, n = dense_n_conc) {
  ratio^-((n - 1L):0)
}

#' Concentration interval over which a truth falls from 90% to 10% of its range
#'
#' The range is `top - bot` of the generating curve, so a plateau truth is
#' read over its own 30% decline, not towards zero.
#' @param spec A scenario list; a log1p truth is read on concentration.
#' @return A named vector of `lo` and `hi`.
#' @noRd
dense_decline <- function(spec, upper = 10) {
  rng <- spec$top - spec$bot
  at <- function(p) {
    stats::uniroot(function(x) part2_mean(x, spec) - (spec$bot + p * rng),
                   c(0, upper), tol = 1e-12)$root
  }
  c(lo = at(0.9), hi = at(0.1))
}

#' The model-average scenarios of the dense design at a given ratio
#'
#' `index` 301 to 304 fixes the seeds: do not reorder.
#' @noRd
dense_scenarios <- function(design, ratio = dense_ratio) {
  geometric_scenarios(design, "dense", ratio, dense_n_conc, 300L)
}

#' The model-average scenarios of the fine design at a given ratio
#'
#' `index` 381 to 384 fixes the seeds: do not reorder.
#' @noRd
fine_scenarios <- function(design, ratio = fine_ratio) {
  geometric_scenarios(design, "fine", ratio, fine_n_conc, 380L)
}

#' Model-average scenarios of a geometric design ending at 1
#'
#' Part 3's `geo_r3_p70` and `geo_r3_full` truths (T1 and T2, plateau 0.70 and
#' full decline) moved onto the design's log axis as `logaxis_scenarios()`
#' moves them: the threshold or EC50 at the same concentration, and `beta`
#' chosen so that the EC10 is the concentration-axis truth's.
#' @param id The design's name, used for its cells and for `part3_levels()`.
#' @param index0 One less than the first seed index.
#' @noRd
geometric_scenarios <- function(design, id, ratio, n_conc, index0) {
  ax <- fit_axis(c(0, dense_levels(ratio, n_conc)))
  if (!identical(ax$axis, "log1p")) {
    stop("the axis rule does not put the ", id, " design on log1p", call. = FALSE)
  }
  base <- part3_scenarios(design)
  out <- base[base$cell %in% c("geo_r3_p70", "geo_r3_full"), ]
  # The EC10 of each concentration-axis truth, before the truth is moved.
  ec10 <- vapply(seq_len(nrow(out)), function(i) part2_true_ecx(as.list(out[i, ]), 10),
                 numeric(1))
  out$trials <- NA_integer_
  out$x_fit <- "log1p"
  out$offset <- ax$offset
  for (i in seq_len(nrow(out))) {
    s <- as.list(out[i, ])
    s$nec <- if (is.na(s$nec)) NA_real_ else log1p(s$nec / s$offset)
    s$ec50 <- if (is.na(s$ec50)) NA_real_ else log1p(s$ec50 / s$offset)
    s$beta <- logaxis_beta(s, ec10[i])
    out[i, c("nec", "ec50", "beta")] <- s[c("nec", "ec50", "beta")]
  }
  out$cell <- sub("^geo_", paste0(id, "_"), out$cell)
  out$levels <- id
  out$scenario <- paste0(ifelse(out$truth_model == "nec4param", "T1_", "T2_"), out$cell)
  out$group <- 9L
  out$arm <- "E"
  out$index <- index0 + seq_len(nrow(out))
  rownames(out) <- NULL
  out
}

#' One model-average scenario of the dense or fine design as a list
#' @noRd
dense_scenario <- function(design, id) {
  sc <- rbind(dense_scenarios(design), fine_scenarios(design))
  row <- sc[sc$scenario == id, , drop = FALSE]
  if (nrow(row) != 1L) stop("unknown scenario ", id, call. = FALSE)
  as.list(row)
}

#' The single-equation scenarios of the dense design
#'
#' Part 2's nine D1 truths, built on the dense design's fitted axis around the
#' gap that holds R15's threshold: `nec` at the lower level of that gap, at its
#' middle or 0.9 of the way across, and `exp(beta) = k / gap` with k = 1, 3 or
#' 10, all in `log1p(conc / offset)`. `top`, `bot` and `sigma` are R15's, as in
#' Part 2. `index` 305 to 313 fixes the seeds: do not reorder.
#' @noRd
dense_a_scenarios <- function(design, ratio = dense_ratio) {
  t1 <- design$truth$nec4param
  lv <- dense_levels(ratio)
  offset <- fit_axis(c(0, lv))$offset
  c1 <- max(lv[lv <= t1[["nec"]]])
  c2 <- min(lv[lv > t1[["nec"]]])
  x1 <- log1p(c1 / offset)
  x2 <- log1p(c2 / offset)
  pos <- c(lo = x1, mid = (x1 + x2) / 2, hi = x1 + 0.9 * (x2 - x1))
  a <- expand.grid(k = c(1, 3, 10), pos = names(pos), stringsAsFactors = FALSE)
  out <- data.frame(
    scenario = sprintf("A_dense_%s_k%02d", a$pos, a$k), cell = "dense_r3_p70",
    truth_model = "nec4param", levels = "dense", n_rep = dense_n_rep,
    plateau = "0.70", group = 9L, top = t1[["top"]], bot = t1[["bot"]],
    beta = log(a$k / (x2 - x1)), nec = unname(pos[a$pos]), ec50 = NA_real_,
    sigma = t1[["sigma"]], prior_type = "uninformative", index = 304L + seq_len(nrow(a)),
    family = "gaussian", shape = NA_real_, arm = "A", trials = NA_integer_,
    x_fit = "log1p", offset = offset, pos = a$pos, k = a$k, c1 = c1, c2 = c2,
    stringsAsFactors = FALSE
  )
  out
}

#' One single-equation scenario of the dense design or of D1_r3 as a list
#' @noRd
dense_a_scenario <- function(design, id) {
  sc <- dense_a_scenarios(design)
  row <- sc[sc$scenario == id, , drop = FALSE]
  if (!nrow(row)) {
    sc <- d1r3_scenarios(design)
    row <- sc[sc$scenario == id, , drop = FALSE]
  }
  if (nrow(row) != 1L) stop("unknown scenario ", id, call. = FALSE)
  as.list(row)
}

#' The single-equation comparator of the dense design (D1_r3)
#'
#' Part 2's nine D1 truths at R15's levels, with three observations per
#' concentration as in the dense design, under both prior sets, on the axis
#' `fit_axis()` chooses for R15's levels (concentration). The default set takes
#' `index` 721 to 729 and new datasets; the regularising set takes 730 to 738
#' and fits the same datasets (`data_index`), so that the two sets differ only
#' in the prior and the fit seeds. Do not reorder.
#' @noRd
d1r3_scenarios <- function(design) {
  if (!identical(fit_axis(design$levels)$axis, "conc")) {
    stop("the axis rule does not put R15's levels on concentration", call. = FALSE)
  }
  a <- part2_scenarios(design)
  a <- a[a$arm == "A" & a$design == "D1", ]
  base <- data.frame(
    scenario = sub("^A_D1_", "A_D1_r3_", a$scenario), cell = "D1_r3",
    truth_model = "nec4param", levels = "R15", n_rep = 3L, plateau = "0.70",
    group = 9L, top = a$top, bot = a$bot, beta = a$beta, nec = a$nec, ec50 = NA_real_,
    sigma = a$sigma, prior_type = NA_character_, index = NA_integer_, family = "gaussian",
    shape = NA_real_, arm = "A", trials = NA_integer_, x_fit = "recorded",
    offset = NA_real_, pos = a$pos, k = a$k, stringsAsFactors = FALSE
  )
  uninf <- base
  uninf$prior_type <- "uninformative"
  uninf$index <- 720L + seq_len(nrow(base))
  reg <- base
  reg$prior_type <- "regularizing"
  reg$index <- 729L + seq_len(nrow(base))
  out <- rbind(uninf, reg)
  out$data_index <- c(uninf$index, uninf$index)
  suffix <- ifelse(out$prior_type == "regularizing", "_reg", "_uninf")
  out$scenario <- paste0(out$scenario, suffix)
  out$cell <- paste0(out$cell, suffix)
  out$n_datasets <- 100L
  rownames(out) <- NULL
  out
}

#' How the ratio of the dense series was chosen
#'
#' For each ratio from 1.5 to 1.7 in steps of 0.005, the number of positive
#' levels strictly inside the 10-90% decline of each model-average truth,
#' with the truths built at that ratio's offset. `dense_ratio` must be the
#' middle of the run of ratios that put the most levels inside the declines;
#' the function stops otherwise.
#' @return A list of `scan` (one row per ratio and truth), `chosen` (the
#'   ratio, the run it is the middle of, lowest level, axis, offset and the
#'   CVs of `fit_axis()`), `levels` and `declines` (the interval of each truth
#'   at the chosen ratio and the levels inside it).
#' @noRd
dense_derivation <- function(design, ratios = seq(1.5, 1.7, by = 0.005)) {
  one <- function(r) design_declines(dense_scenarios(design, r), dense_levels(r), r)
  scan <- do.call(rbind, lapply(ratios, one))
  total <- tapply(scan$n_inside, scan$ratio, sum)
  r <- as.numeric(names(total))
  best <- which(total == max(total))
  middle <- (r[min(best)] + r[max(best)]) / 2
  if (any(diff(best) != 1L) || !isTRUE(all.equal(middle, dense_ratio))) {
    stop("dense_ratio ", dense_ratio, " is not the middle of one run of the ratios ",
         "with the most levels inside the declines", call. = FALSE)
  }
  ax <- fit_axis(c(0, dense_levels()))
  chosen <- data.frame(ratio = dense_ratio, feasible_lo = r[min(best)],
                       feasible_hi = r[max(best)], lowest = min(dense_levels()),
                       n_conc = dense_n_conc, n_rep = dense_n_rep, axis = ax$axis,
                       offset = ax$offset, cv_conc = ax$cv_conc, cv_log = ax$cv_log)
  list(scan = scan, chosen = chosen, levels = c(0, dense_levels()),
       declines = one(dense_ratio))
}

#' The 10-90% decline of each scenario's truth and the levels inside it
#'
#' @param sc Model-average scenarios built at `ratio`.
#' @param lv The positive levels at `ratio`.
#' @return One row per scenario: `ratio`, `scenario`, `lo`, `hi`, `n_inside`
#'   (levels strictly inside) and `inside` (those levels).
#' @noRd
design_declines <- function(sc, lv, ratio) {
  d <- t(vapply(seq_len(nrow(sc)), function(i) dense_decline(as.list(sc[i, ])),
                numeric(2)))
  data.frame(ratio = ratio, scenario = sc$scenario, lo = d[, 1], hi = d[, 2],
             n_inside = vapply(seq_len(nrow(sc)), function(i) {
               sum(lv > d[i, 1] & lv < d[i, 2])
             }, integer(1)),
             inside = vapply(seq_len(nrow(sc)), function(i) {
               paste(signif(lv[lv > d[i, 1] & lv < d[i, 2]], 4), collapse = ", ")
             }, ""), stringsAsFactors = FALSE)
}

#' How the ratio of the fine series was chosen
#'
#' Steps down from 1.18 by 0.0005, with the truths built at each ratio's
#' offset, and takes the first contiguous run of ratios at which every T1
#' decline holds at least three levels. `fine_ratio` must be the middle of
#' that run and meet the rule itself; the function stops otherwise.
#' @return As `dense_derivation()`; `chosen` also gives the starting ratio,
#'   the feasible run (`feasible_lo`, `feasible_hi`) and the number of levels
#'   below T1's threshold.
#' @noRd
fine_derivation <- function(design, ratios = round(seq(1.18, 1.15, by = -0.0005), 4)) {
  one <- function(r) {
    design_declines(fine_scenarios(design, r), dense_levels(r, fine_n_conc), r)
  }
  t1_ok <- function(d) all(d$n_inside[grepl("^T1_", d$scenario)] >= 3)
  scan <- do.call(rbind, lapply(ratios, one))
  ok <- vapply(ratios, function(r) t1_ok(scan[scan$ratio == r, ]), logical(1))
  if (!any(ok)) stop("no ratio in the scan meets the rule", call. = FALSE)
  first <- which(ok)[1]
  last <- first
  while (last < length(ok) && ok[last + 1L]) last <- last + 1L
  middle <- (ratios[first] + ratios[last]) / 2
  if (!isTRUE(all.equal(middle, fine_ratio)) || !t1_ok(one(fine_ratio))) {
    stop("the middle of the feasible ratios is ", middle, ", not fine_ratio ",
         fine_ratio, call. = FALSE)
  }
  lv <- dense_levels(fine_ratio, fine_n_conc)
  ax <- fit_axis(c(0, lv))
  chosen <- data.frame(start = 1.18, feasible_hi = ratios[first],
                       feasible_lo = ratios[last], ratio = fine_ratio, lowest = min(lv),
                       n_conc = fine_n_conc, n_rep = dense_n_rep, axis = ax$axis,
                       offset = ax$offset, cv_conc = ax$cv_conc, cv_log = ax$cv_log,
                       n_below_threshold = sum(lv < design$truth$nec4param[["nec"]]))
  list(scan = scan, chosen = chosen, levels = c(0, lv), declines = one(fine_ratio))
}

#' Formula of one equation on a scenario's fitted axis
#' @noRd
dense_formula <- function(eq, spec) {
  x <- if (identical(spec$x_fit, "log1p")) "log_conc" else "conc"
  stats::as.formula(paste0("response ~ crf(", x, ", model = ", deparse(eq), ")"))
}

#' Fit one Gaussian equation to a dataset on the scenario's fitted axis
#' @noRd
dense_bnec <- function(eq, data, prior, spec, seed, cores = 4, ...) {
  set.seed(seed)
  bayesnec::bnec(dense_formula(eq, spec),
                 data = data, family = stats::gaussian(), prior = prior,
                 prior_type = spec$prior_type, seed = seed, backend = "cmdstanr",
                 cores = cores, refresh = 0, silent = 2, ...)
}

#' Fixed nec4param prior of a single-equation scenario, from dataset 0
#' @noRd
dense_a_priors <- function(spec, design, root) {
  path <- file.path(root, "priors", paste0(spec$scenario, ".rds"))
  d0 <- part3_simulate(spec, design, 0)
  prior <- suppressMessages(bayesnec::get_priors(
    dense_formula("nec4param", spec), data = d0,
    family = stats::gaussian(), prior_type = spec$prior_type
  ))
  if (!file.exists(path)) part2_save(prior, path)
  prior
}

#' Fit nec4param to one dataset, refit it where it fails 0.125%, score both
#'
#' Each stage gets its diagnostics, its estimates on concentration (on the
#' log axis the inverse is passed explicitly, because a single fit keeps no
#' `conc` column) and its verdict under every rule. `necbeta` reads the
#' bracketing levels on the fitted axis, where `nec` is sampled. Also fits the
#' concentration-axis D1 variants of R/priorset.R.
#' @noRd
dense_run_a <- function(spec, design, rep, root, prior, cores = 4,
                        rules = part3_rules()) {
  p <- part3_paths(root, spec$scenario, rep)
  if (file.exists(p$out)) return(invisible("skipped"))
  seed <- part2_seed(spec, rep)
  data <- part3_simulate(spec, design, rep)
  log_axis <- identical(spec$x_fit, "log1p")
  xform <- if (log_axis) function(z) spec$offset * expm1(z)
  fit1 <- part2_timed(function() dense_bnec("nec4param", data, prior, spec, seed, cores))
  part2_save(fit1$value, p$fit_primary)
  stages <- list(primary = fit1$value)
  timing <- data.frame(stage = "primary", elapsed_s = fit1$elapsed_s,
                       new_programs = fit1$new_programs)
  if (part2_fails_p0125(part2_diagnostics(fit1$value))) {
    fit2 <- part2_timed(function() part2_refit(fit1$value, seed, cores))
    part2_save(fit2$value, p$fit_refit)
    stages$refit <- fit2$value
    timing <- rbind(timing, data.frame(stage = "refit", elapsed_s = fit2$elapsed_s,
                                       new_programs = fit2$new_programs))
  }
  x_levels <- part3_levels(design, spec$levels)
  if (log_axis) x_levels <- log1p(x_levels / spec$offset)
  t0 <- proc.time()[["elapsed"]]
  notes <- character()
  scored <- lapply(names(stages), function(st) {
    x <- stages[[st]]
    e <- part2_equation_estimates(x, xform)
    notes <<- c(notes, e$notes)
    d <- part2_diagnostics(x)
    eq <- cbind(stage = st, d[, setdiff(names(d), "wi_full")], part2_equation_summary(e),
                stringsAsFactors = FALSE)
    for (r in rules$rule) {
      eq[[paste0("pass_", r)]] <- passes_rule(d, rules$div_max[rules$rule == r])
    }
    nb <- part2_necbeta_all(x, x_levels)
    list(eq = eq, necbeta = if (!is.null(nb)) cbind(stage = st, nb))
  })
  timing$score_s <- proc.time()[["elapsed"]] - t0
  out <- list(
    arm = "A", scenario = spec$scenario, rep = rep, seed = seed,
    data_seed = part3_data_seed(spec, rep), spec = spec,
    truth = part2_truth_all(spec), data = data,
    eq = dplyr::bind_rows(lapply(scored, `[[`, "eq")),
    necbeta = dplyr::bind_rows(lapply(scored, `[[`, "necbeta")),
    notes = unique(notes), timing = timing, session = part2_session()
  )
  part2_save(out, p$out)
  invisible("done")
}

#' The SBC cells of the dense design
#'
#' Part 4's seven equations. `cell_index` 314 to 320 fixes the seeds as in
#' Part 4: do not reorder.
#' @noRd
dense_sbc_cells <- function() {
  g <- data.frame(equation = part4_sbc_equations, design = "dense_r3_p70",
                  stringsAsFactors = FALSE)
  g$cell <- paste(g$design, g$equation, sep = "__")
  g$cell_index <- 313L + seq_len(nrow(g))
  g$family <- "gaussian"
  g$scale <- "log1p"
  g$trials <- NA_integer_
  g
}

#' Design of a dense SBC cell, in the form of `part5_sbc_design()`
#'
#' Dataset 0 of `T1_dense_r3_p70` sets the priors, as Part 4 takes the T1
#' scenario of each design.
#' @noRd
dense_sbc_design <- function(design, cell) {
  spec <- dense_scenario(design, paste0("T1_", cell$design))
  offset <- spec$offset
  conc <- rep(part3_levels(design, spec$levels), each = spec$n_rep)
  x <- log1p(conc / offset)
  list(spec = spec, prior_type = spec$prior_type, family = "gaussian",
       trials = NA_integer_, log1p = TRUE, offset = offset, conc = conc, x = x,
       grid = seq(min(x), max(x), length.out = 500),
       xform = function(z) offset * expm1(z),
       d0 = part3_simulate(spec, design, 0))
}
