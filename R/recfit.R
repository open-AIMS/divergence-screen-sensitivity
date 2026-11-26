# The stored results brought to the production bayesnec commit (recfit, plan
# section 11). For every stored model-average dataset of Parts 2-4 and the
# log-axis refit, `ecxll5` alone is fitted again with the dataset's fit seed
# and fixed priors, through both routes, and the averages under every rule are
# recomputed from the stored fits of the other equations. The stored SBC cells
# of `ecxll5` are fitted again in full, with second runs. Builds on
# R/part3_run.R, R/part2_average.R, R/stacking.R, R/sbc2.R and R/priorset.R.

#' The stored model-average scenarios, with where their fits are kept
#'
#' One row per scenario of Part 2's arm B, Parts 3 and 4 and the log-axis
#' refit, in the columns of `logaxis_conc_scenarios()`. `source` is the
#' scratch directory of the stored fits and `layout` names their file layout.
#' `superseded` marks the concentration-axis cells that the log-axis refit
#' replaced.
#' @noRd
recfit_scenarios <- function(design) {
  conc <- logaxis_conc_scenarios(design)
  cols <- names(conc)
  out <- rbind(priorset_armb(design)[, cols], conc, logaxis_scenarios(design)[, cols])
  out$source <- c(B = "part2/armB", C = "part3", D = "part4", L = "logaxis")[out$arm]
  out$layout <- ifelse(out$arm == "B", "part2", "part3")
  out$n_datasets <- ifelse(out$arm == "B", 100L, 50L)
  out$superseded <- out$cell %in% logaxis_moved_cells
  rownames(out) <- NULL
  out
}

#' One stored scenario as a list
#' @noRd
recfit_scenario <- function(design, id) {
  sc <- recfit_scenarios(design)
  row <- sc[sc$scenario == id, , drop = FALSE]
  if (nrow(row) != 1L) stop("unknown scenario ", id, call. = FALSE)
  as.list(row)
}

#' Simulate one dataset of a stored scenario, as its own pipeline did
#'
#' Part 2's arm B simulates with `part2_simulate()`; `part3_simulate()` gives
#' the same data from the scenario's row.
#' @noRd
recfit_simulate <- function(spec, design, rep) {
  if (identical(spec$layout, "part2")) {
    return(part2_simulate(part2_scenario(design, spec$scenario), design, rep))
  }
  part3_simulate(spec, design, rep)
}

#' Files of one stored dataset
#'
#' `done` is the file the pipeline wrote last, which holds the seed, the data,
#' the equations it refitted and its commit; `data` the file holding the data.
#' @noRd
recfit_stored_paths <- function(divsens, spec, rep) {
  root <- file.path(divsens, spec$source)
  prior <- file.path(root, "priors", paste0(spec$scenario, ".rds"))
  if (identical(spec$layout, "part2")) {
    p <- part2_paths(root, spec$scenario, rep)
    return(list(fit_primary = p$fit_primary, fit_refit = p$fit_refit,
                done = p$sum_refit, data = p$sum_primary, prior = prior))
  }
  p <- part3_paths(root, spec$scenario, rep)
  list(fit_primary = p$fit_primary, fit_refit = p$fit_refit, done = p$out,
       data = p$out, prior = prior)
}

#' Formula of one equation for a stored scenario
#' @noRd
recfit_formula <- function(spec, model = "ecxll5") {
  x <- if (identical(spec$x_fit, "log1p")) "log_conc" else "conc"
  y <- if (identical(spec$family, "binomial")) "response | trials(trials)" else "response"
  stats::as.formula(paste0(y, " ~ crf(", x, ", model = ", deparse(model), ")"))
}

#' Fit `ecxll5` alone with a scenario's family, fixed prior and fit seed
#'
#' The call of `part2_bnec()` and `part3_bnec_family()` with the one
#' equation. A fit alone receives the initial values the equation receives
#' in the set, which the sample check of plan section 11 confirms.
#' @noRd
recfit_bnec <- function(data, prior, seed, spec, cores = 4) {
  set.seed(seed)
  bayesnec::bnec(recfit_formula(spec), data = data, family = part3_family(spec),
                 prior = prior, prior_type = spec$prior_type, seed = seed,
                 backend = "cmdstanr", cores = cores, refresh = 0, silent = 2)
}

#' Both routes of `ecxll5` for one dataset
#'
#' The primary route is the fit at the default settings. The refit route
#' refits it with `part2_refit()` where it fails 0.125%, as
#' `part2_refit_set()` does; otherwise, or where the refit fails, the route
#' keeps the primary fit, as the set does.
#' @return A list of `primary` and `refit`, each with `fit` (NULL where
#'   `ecxll5` did not fit), `refitted`, `error`, `diag` and `elapsed_s`.
#' @noRd
recfit_fit_ecxll5 <- function(data, prior, seed, spec, cores = 4) {
  t0 <- proc.time()[["elapsed"]]
  fit <- tryCatch(recfit_bnec(data, prior, seed, spec, cores), error = function(e) e)
  primary <- list(route = "primary", fit = NULL, refitted = FALSE, error = NULL,
                  diag = NULL)
  if (inherits(fit, "error")) {
    primary$error <- conditionMessage(fit)
  } else {
    primary$fit <- fit
    primary$diag <- part2_diagnostics(fit)
  }
  primary$elapsed_s <- proc.time()[["elapsed"]] - t0
  refit <- primary
  refit$route <- "refit"
  refit$elapsed_s <- 0
  if (!is.null(primary$fit) && part2_fails_p0125(primary$diag)) {
    t1 <- proc.time()[["elapsed"]]
    rf <- tryCatch(part2_refit(primary$fit, seed, cores), error = function(e) e)
    if (inherits(rf, "error")) {
      refit$error <- conditionMessage(rf)
    } else {
      refit$fit <- rf
      refit$refitted <- TRUE
      refit$diag <- part2_diagnostics(rf)
    }
    refit$elapsed_s <- proc.time()[["elapsed"]] - t1
  }
  list(primary = primary, refit = refit)
}

#' One row per route describing the `ecxll5` fits of a dataset
#' @noRd
recfit_ecxll5_table <- function(rf) {
  dplyr::bind_rows(lapply(rf, function(r) {
    d <- r$diag
    data.frame(route = r$route, fitted = !is.null(r$fit), refitted = isTRUE(r$refitted),
               error = if (is.null(r$error)) NA_character_ else r$error,
               n_div = if (is.null(d)) NA_real_ else d$n_div,
               div_ratio = if (is.null(d)) NA_real_ else d$div_ratio,
               max_rhat = if (is.null(d)) NA_real_ else d$max_rhat,
               min_ess = if (is.null(d)) NA_real_ else d$min_ess,
               elapsed_s = r$elapsed_s, stringsAsFactors = FALSE)
  }))
}

#' Both routes of a stored dataset averaged again with its refitted `ecxll5`
#'
#' The sets are those of `ecxll5_route_sets()`, averaged with the dataset's
#' own averaging seeds, as `part3_run_rep()` averages them.
#' @param st,done The stored paths and the stored file written last.
#' @param rf The two `ecxll5` files, as read.
#' @return A list of `routes` (each the result of `part2_average_fit()`) and
#'   `refitted`.
#' @noRd
recfit_average <- function(spec, rep, st, done, rf, seed, cores = 4,
                           rules = part3_rules()) {
  stored_refit <- if (file.exists(st$fit_refit)) readRDS(st$fit_refit)
  sets <- ecxll5_route_sets(readRDS(st$fit_primary), stored_refit, done$refitted, rf, seed)
  rm(stored_refit)
  routes <- list(primary = part2_average_fit(
    sets$primary, part3_avg_seeds(spec, rep, 1, rules), cores, rules
  ))
  routes$primary$eq$stage <- "primary"
  if (!is.null(sets$refit)) {
    routes$refit <- part2_average_fit(
      sets$refit, part3_avg_seeds(spec, rep, 2, rules), cores, rules
    )
    routes$refit$eq$stage <- ifelse(routes$refit$eq$model %in% sets$refitted,
                                    "refit", "primary")
  } else {
    # With nothing refitted the refit route is the primary set.
    routes$refit <- routes$primary
  }
  list(routes = routes, refitted = sets$refitted)
}

#' Refit `ecxll5` for one stored dataset and average both routes again
#'
#' Writes the two `ecxll5` files that `stacking_ecxll5_paths()` names (kept on
#' the cluster) and `<out_root>/out/<scenario>/rep_NNN.rds`, in the form of
#' `part3_run_rep()`'s output. The sets are those of `ecxll5_route_sets()`,
#' averaged with the dataset's own averaging seeds. Stops if the stored
#' dataset is not complete or its seed or data differ from the definition.
#' @noRd
recfit_run_rep <- function(spec, design, rep, divsens, out_root, cores = 4,
                           rules = part3_rules()) {
  out_path <- file.path(out_root, "out", spec$scenario, sprintf("rep_%03d.rds", rep))
  if (file.exists(out_path)) return(invisible("skipped"))
  st <- recfit_stored_paths(divsens, spec, rep)
  if (!file.exists(st$done)) {
    stop("the stored set of ", spec$scenario, " dataset ", rep, " is not complete",
         call. = FALSE)
  }
  done <- readRDS(st$done)
  seed <- part2_seed(spec, rep)
  data <- recfit_simulate(spec, design, rep)
  stored_data <- readRDS(st$data)$data
  if (!isTRUE(all.equal(as.numeric(done$seed), seed)) ||
        !identical(as.numeric(stored_data$response), as.numeric(data$response))) {
    stop(spec$scenario, " dataset ", rep, ": the stored seed or data differ from the ",
         "definition", call. = FALSE)
  }
  ex <- stacking_ecxll5_paths(divsens, spec, rep)
  t0 <- proc.time()[["elapsed"]]
  if (!all(file.exists(ex))) {
    prior <- readRDS(st$prior)[["ecxll5"]]
    rf <- recfit_fit_ecxll5(data, prior, seed, spec, cores)
    for (r in names(rf)) {
      part2_save(c(rf[[r]], list(scenario = spec$scenario, rep = rep, seed = seed,
                                 session = part2_session())), ex[[r]])
    }
  }
  fit_s <- proc.time()[["elapsed"]] - t0
  rf <- lapply(ex, readRDS)
  t1 <- proc.time()[["elapsed"]]
  av <- recfit_average(spec, rep, st, done, rf, seed, cores, rules)
  bind <- function(part) {
    dplyr::bind_rows(lapply(names(av$routes), function(r) {
      cbind(route = r, av$routes[[r]][[part]], stringsAsFactors = FALSE)
    }))
  }
  sha <- function(x) {
    v <- x$session$bayesnec_sha
    if (is.null(v)) NA_character_ else v
  }
  stored_eq <- if (identical(spec$layout, "part2")) {
    dplyr::bind_rows(cbind(route = "primary", readRDS(st$data)$eq, stringsAsFactors = FALSE),
                     cbind(route = "refit", done$eq, stringsAsFactors = FALSE))
  } else {
    done$eq
  }
  stored_ecxll5 <- stored_eq[stored_eq$model == "ecxll5",
                             intersect(c("route", "n_div", "div_ratio", "max_rhat", "min_ess"),
                                       names(stored_eq)), drop = FALSE]
  out <- list(
    arm = "R", scenario = spec$scenario, rep = rep, seed = seed,
    data_seed = part3_data_seed(spec, rep), spec = spec,
    truth = part2_truth_all(spec), data = data,
    stored_refitted = done$refitted, refitted = av$refitted,
    ecxll5 = recfit_ecxll5_table(rf), stored_ecxll5 = stored_ecxll5,
    eq = bind("eq"), avg = bind("avg"),
    notes = unique(unlist(lapply(av$routes, `[[`, "notes"))),
    inputs = data.frame(role = c("stored", "ecxll5_primary", "ecxll5_refit"),
                        file = c(st$done, unname(ex)),
                        bayesnec_sha = c(sha(done), sha(rf$primary), sha(rf$refit)),
                        stringsAsFactors = FALSE),
    timing = data.frame(fit_s = fit_s,
                        ecxll5_s = sum(vapply(rf, `[[`, numeric(1), "elapsed_s")),
                        average_s = proc.time()[["elapsed"]] - t1),
    session = part2_session()
  )
  part2_save(out, out_path)
  invisible("done")
}

#' The stored SBC cells of `ecxll5` that plan section 11 refits in full
#'
#' The rows of `sbc2_cells()` whose first runs were made at bd160b83, with
#' the cell index, and so the data, fit and prior seeds, of the first run.
#' @noRd
recfit_sbc_cells <- function(design) {
  cl <- sbc2_cells(design)
  cl <- cl[!cl$in_sbc2, ]
  if (!setequal(cl$cell, guard_ecxll5_cells)) {
    stop("the refitted ecxll5 cells differ from guard_ecxll5_cells", call. = FALSE)
  }
  rownames(cl) <- NULL
  cl
}

#' Prior draws of a refitted SBC cell, made as its first run made them
#'
#' Part 4's cell with `part4_sbc_prior_draws()`, the log-axis cells with
#' `part5_sbc_prior_draws()`, each with the first run's prior seed.
#' @noRd
recfit_sbc_prior_draws <- function(cell, dd, cores = 4) {
  seed <- 9e8 + cell$cell_index
  if (identical(cell$source, "part4")) {
    return(part4_sbc_prior_draws(cell$equation, dd, seed = seed, cores = cores))
  }
  part5_sbc_prior_draws(cell$equation, dd, seed = seed, cores = cores)
}

#' Paths of a refitted SBC cell's prior file and of draw i's two runs
#' @noRd
recfit_sbc_paths <- function(root, cell, i) {
  sbc <- file.path(root, "sbc")
  list(prior = file.path(sbc, "priors", paste0(cell$cell, ".rds")),
       first = file.path(sbc, "out", cell$cell, sprintf("draw_%03d.rds", i)),
       second = file.path(sbc, "second", cell$cell, sprintf("draw_%03d.rds", i)))
}

#' Whether a new prior file repeats the stored one
#'
#' Compares the true values drawn, the prior entries and the program's code.
#' @noRd
recfit_prior_compare <- function(new, old) {
  num <- function(d) unname(as.matrix(d))
  same_prior <- function(a, b) {
    key <- function(x) {
      x <- as.data.frame(x)[, c("prior", "class", "nlpar", "lb", "ub")]
      x[is.na(x)] <- ""
      sort(do.call(paste, c(x, sep = "|")))
    }
    identical(key(a), key(b))
  }
  data.frame(
    cell = new$cell$cell,
    draws_identical = identical(num(new$draws), num(old$draws)) &&
      identical(names(new$draws), names(old$draws)),
    draws_max_abs_diff = if (identical(dim(new$draws), dim(old$draws))) {
      max(abs(num(new$draws) - num(old$draws)))
    } else {
      NA_real_
    },
    prior_identical = same_prior(new$prior, old$prior),
    stancode_identical = identical(unname(new$stancode_md5), unname(old$stancode_md5)),
    old_sha = if (is.null(old$session$bayesnec_sha)) NA_character_ else
      old$session$bayesnec_sha,
    new_sha = new$session$bayesnec_sha, stringsAsFactors = FALSE
  )
}

#' First and second runs of one draw of a refitted SBC cell
#'
#' The first run is `part5_sbc_one()`, which repeats Part 4's data and fit and
#' adds the NSEC; the second is `sbc2_one()`, seed + 7e8. Where the stored
#' first run can be read, the first run records whether its data and true
#' values are identical to it, and the largest difference in the data, which
#' the rewritten curve changes in the last digits. Each run already written is
#' skipped.
#' @noRd
recfit_sbc_draw <- function(cell, dd, pd, i, root, stored_first = NULL, cores = 4) {
  pa <- recfit_sbc_paths(root, cell, i)
  status <- character()
  if (!file.exists(pa$first)) {
    t0 <- proc.time()[["elapsed"]]
    res <- part5_sbc_one(cell, dd, pd, i, cores)
    res$source <- cell$source
    res$stored_data_match <- NA
    res$stored_data_max_diff <- NA_real_
    res$stored_theta_match <- NA
    if (!is.null(stored_first) && file.exists(stored_first)) {
      s <- readRDS(stored_first)
      res$stored_data_match <- identical(as.numeric(s$data), as.numeric(res$data))
      res$stored_data_max_diff <- max(abs(as.numeric(s$data) - as.numeric(res$data)))
      res$stored_theta_match <- identical(unname(s$theta), unname(res$theta))
    }
    res$seconds <- proc.time()[["elapsed"]] - t0
    res$session <- part2_session()
    part2_save(res, pa$first)
    status <- c(status, if (is.null(res$error)) "first done" else "first fit error")
  }
  if (!file.exists(pa$second)) {
    t0 <- proc.time()[["elapsed"]]
    res <- sbc2_one(cell, dd, pd, i, pa$first, cores)
    res$seconds <- proc.time()[["elapsed"]] - t0
    res$session <- part2_session()
    part2_save(res, pa$second)
    status <- c(status, if (is.null(res$error)) "second done" else "second fit error")
  }
  if (!length(status)) "skipped" else paste(status, collapse = ", ")
}

#' Whether the equations of two fitted sets have identical draws
#'
#' Compares, for every equation of either set other than those in `skip`, the
#' posterior draws of every variable, the sampler's NUTS diagnostics and the
#' pointwise LOO elpd.
#' @param old,new `bayesmanecfit` or `bayesnecfit` objects, or NULL.
#' @return A data frame, one row per equation.
#' @noRd
recfit_compare_sets <- function(old, new, skip = character()) {
  fits_of <- function(x) if (is.null(x)) list() else part2_brmsfits(x)
  fo <- fits_of(old)
  fn <- fits_of(new)
  models <- setdiff(union(names(fo), names(fn)), skip)
  same <- function(a, b) isTRUE(identical(a, b))
  dplyr::bind_rows(lapply(models, function(m) {
    a <- fo[[m]]
    b <- fn[[m]]
    row <- data.frame(model = m, in_old = !is.null(a), in_new = !is.null(b),
                      draws_identical = NA, max_abs_diff = NA_real_, nuts_identical = NA,
                      loo_identical = NA, stringsAsFactors = FALSE)
    if (is.null(a) || is.null(b)) return(row)
    da <- as.matrix(posterior::as_draws_df(a))
    db <- as.matrix(posterior::as_draws_df(b))
    row$draws_identical <- same(dimnames(da), dimnames(db)) && same(unname(da), unname(db))
    row$max_abs_diff <- if (same(dim(da), dim(db))) max(abs(da - db)) else NA_real_
    row$nuts_identical <- same(brms::nuts_params(a)$Value, brms::nuts_params(b)$Value)
    la <- a$criteria$loo$pointwise
    lb <- b$criteria$loo$pointwise
    row$loo_identical <- same(unname(la), unname(lb))
    row
  }))
}

#' Sample check of plan section 11 for one stored dataset
#'
#' Fits the whole set again at the installed commit, both routes, as the
#' stored pipeline did (`part2_run_b()` and `part2_run_b_refit()` for Part 2's
#' arm B, `part3_run_rep()` otherwise), with priors rebuilt from dataset 0 as
#' it rebuilt them. Compares every equation other than `ecxll5` with the
#' stored fits, and the `ecxll5` of the new set with `ecxll5` fitted alone by
#' `recfit_fit_ecxll5()`. Also averages the stored fits with the refitted
#' `ecxll5` as `recfit_run_rep()` does, for comparison with the new set's own
#' averages. Fits go under `<out_root>/check/`; the comparison to
#' `<out_root>/check/compare/<scenario>/rep_NNN.rds`.
#' @noRd
recfit_check_rep <- function(spec, design, rep, divsens, out_root, cores = 4,
                             rules = part3_rules()) {
  root <- file.path(out_root, "check")
  out_path <- file.path(root, "compare", spec$scenario, sprintf("rep_%03d.rds", rep))
  if (file.exists(out_path)) return(invisible("skipped"))
  st <- recfit_stored_paths(divsens, spec, rep)
  done <- readRDS(st$done)
  seed <- part2_seed(spec, rep)
  stored_prior <- readRDS(st$prior)
  t0 <- proc.time()[["elapsed"]]
  if (identical(spec$layout, "part2")) {
    p2 <- part2_scenario(design, spec$scenario)
    prior <- suppressMessages(part2_priors(p2, design))
    part2_run_b(p2, design, rep, root, prior, cores)
    part2_run_b_refit(p2, design, rep, root, cores)
    part3_reaverage_b(p2, rep, root, root, cores, rules)
    np <- part2_paths(root, spec$scenario, rep)
    new_done <- readRDS(np$sum_refit)
    new_out <- readRDS(file.path(root, "armB_rules", spec$scenario,
                                 sprintf("rep_%03d.rds", rep)))
    both <- function(prim, ref) {
      dplyr::bind_rows(cbind(route = "primary", prim$eq, stringsAsFactors = FALSE),
                       cbind(route = "refit", ref$eq, stringsAsFactors = FALSE))
    }
    stored_eq <- both(readRDS(st$data), done)
    new_eq <- both(readRDS(np$sum_primary), new_done)
  } else {
    prior <- suppressMessages(part3_priors(spec, design))
    part3_run_rep(spec, design, rep, root, prior, cores, rules)
    np <- part3_paths(root, spec$scenario, rep)
    new_done <- new_out <- readRDS(np$out)
    stored_eq <- done$eq
    new_eq <- new_out$eq
  }
  set_s <- proc.time()[["elapsed"]] - t0
  same_prior <- isTRUE(all.equal(lapply(prior, as.data.frame),
                                 lapply(stored_prior, as.data.frame)))
  new_refit <- if (file.exists(np$fit_refit)) readRDS(np$fit_refit)
  old_refit <- if (file.exists(st$fit_refit)) readRDS(st$fit_refit)
  new_primary <- readRDS(np$fit_primary)
  sets <- dplyr::bind_rows(
    cbind(route = "primary", recfit_compare_sets(readRDS(st$fit_primary), new_primary,
                                                 "ecxll5")),
    cbind(route = "refit", recfit_compare_sets(old_refit, new_refit, "ecxll5"))
  )
  rm(old_refit)
  # Per-equation estimates and diagnostics; weights and timings are left out.
  key <- c("route", "stage", "model")
  drop <- c("wi_full", "sample_s", "elapsed_s")
  cols <- setdiff(intersect(names(stored_eq), names(new_eq)), c(key, drop))
  k <- intersect(key, names(stored_eq))
  a <- stored_eq[stored_eq$model != "ecxll5", ]
  b <- new_eq[new_eq$model != "ecxll5", ]
  m <- merge(a[, c(k, cols)], b[, c(k, cols)], by = k, suffixes = c("_old", "_new"),
             all = TRUE)
  eq_same <- vapply(cols, function(cl) {
    identical(m[[paste0(cl, "_old")]], m[[paste0(cl, "_new")]])
  }, logical(1))
  # ecxll5 of the new set against ecxll5 fitted alone, as recfit_run_rep() fits it.
  data <- recfit_simulate(spec, design, rep)
  t1 <- proc.time()[["elapsed"]]
  rf <- recfit_fit_ecxll5(data, stored_prior[["ecxll5"]], seed, spec, cores)
  alone_s <- proc.time()[["elapsed"]] - t1
  pick <- function(x) {
    if (is.null(x) || !"ecxll5" %in% names(part2_brmsfits(x))) return(NULL)
    suppressMessages(bayesnec::pull_out(x, model = "ecxll5"))
  }
  in_set_refit <- if ("ecxll5" %in% new_done$refitted) pick(new_refit) else pick(new_primary)
  alone <- dplyr::bind_rows(
    cbind(route = "primary", recfit_compare_sets(pick(new_primary), rf$primary$fit)),
    cbind(route = "refit", recfit_compare_sets(in_set_refit, rf$refit$fit))
  )
  rm(new_primary, new_refit)
  # The averages of recfit_run_rep() against the new set's own.
  av <- recfit_average(spec, rep, st, done, rf, seed, cores, rules)
  mine <- dplyr::bind_rows(lapply(names(av$routes), function(r) {
    cbind(route = r, av$routes[[r]]$avg, stringsAsFactors = FALSE)
  }))
  akeys <- c("route", "rule")
  acols <- c("weight_removed", "ne_q50", "ec10_q50", "ec50_q50", "ec50r_q50", "n_pass")
  am <- merge(mine[, c(akeys, acols)], new_out$avg[, c(akeys, acols)], by = akeys,
              suffixes = c("_recfit", "_set"))
  avg_diff <- cbind(am[, akeys], as.data.frame(lapply(stats::setNames(acols, acols), function(cl) {
    abs(am[[paste0(cl, "_recfit")]] - am[[paste0(cl, "_set")]])
  })))
  # The same averages against the stored ones: a rule that drops ecxll5 in both
  # and keeps the same equations should repeat the stored average.
  stored_avg <- if (identical(spec$layout, "part2")) {
    readRDS(file.path(divsens, "part3", "armB_rules", spec$scenario,
                      sprintf("rep_%03d.rds", rep)))$avg
  } else {
    done$avg
  }
  sm <- merge(mine[, c(akeys, acols, "models_dropped")],
              stored_avg[, c(akeys, acols, "models_dropped")], by = akeys,
              suffixes = c("_recfit", "_stored"))
  avg_stored <- cbind(sm[, akeys],
                      same_pass = sm$models_dropped_recfit == sm$models_dropped_stored,
                      as.data.frame(lapply(stats::setNames(acols, acols), function(cl) {
                        abs(sm[[paste0(cl, "_recfit")]] - sm[[paste0(cl, "_stored")]])
                      })))
  out <- list(scenario = spec$scenario, rep = rep, seed = seed, prior_identical = same_prior,
              stored_refitted = done$refitted, new_refitted = new_done$refitted,
              sets = sets, eq_identical = eq_same, ecxll5_alone = alone,
              ecxll5 = recfit_ecxll5_table(rf), avg_diff = avg_diff,
              avg_stored = avg_stored,
              timing = data.frame(set_s = set_s, alone_s = alone_s),
              session = part2_session())
  part2_save(out, out_path)
  invisible("done")
}

#' Stored model-average scenarios as every report reads them
#'
#' Their averages, weights removed and equation rows, `ecxll5` included, come
#' from the section 11 refits in data/recfit, never from the bd160b83 tables
#' of Parts 2-4 and the log-axis refit (plan section 11). Stops for a
#' superseded scenario, which is not refitted, and where data/recfit does not
#' hold every dataset of a scenario.
#' @param scenarios Names of stored scenarios, as `recfit_scenarios()` lists them.
#' @param partial TRUE for pilots only: report what is missing instead of stopping.
#' @return A list of `scenarios` (with truths), `avg` and `eq`, each with
#'   `prior_type`.
#' @noRd
read_stored_cells <- function(design, scenarios, partial = FALSE,
                              path = "data/recfit/recfit_tables.rds") {
  sc <- recfit_scenarios(design)
  unknown <- setdiff(scenarios, sc$scenario)
  if (length(unknown)) {
    stop("not stored model-average scenarios: ", paste(unknown, collapse = ", "),
         call. = FALSE)
  }
  old <- intersect(scenarios, sc$scenario[sc$superseded])
  if (length(old)) {
    stop("superseded by the log-axis refit and not refitted, so not reported: ",
         paste(old, collapse = ", "), call. = FALSE)
  }
  if (!file.exists(path)) {
    if (!partial) {
      stop(path, " is not collated yet; the stored cells are read from it",
           call. = FALSE)
    }
    message(path, " is not collated yet; no stored cells read")
    return(list(scenarios = NULL, avg = NULL, eq = NULL))
  }
  x <- read_collated(path, design)
  want <- sc[sc$scenario %in% scenarios, ]
  have <- unique(x$avg[x$avg$scenario %in% scenarios, c("scenario", "rep")])
  guard_complete(have$scenario, have$rep, stats::setNames(want$n_datasets, want$scenario),
                 partial, "stored cells in data/recfit")
  keep <- function(d) d[d$scenario %in% scenarios, , drop = FALSE]
  list(scenarios = keep(x$scenarios), avg = keep(x$avg), eq = keep(x$eq))
}

#' Stored SBC draws as every report reads them
#'
#' Takes the SBC tables of stored collated tables (Parts 4 and 5, the log-axis
#' refit) for `designs`, leaves out every stored `ecxll5` cell and adds the
#' first runs of its section 11 refit from data/recfit, for each design the
#' tables hold. Stops for a stored `ecxll5` cell that is not refitted (the
#' superseded concentration-axis cells) and where data/recfit does not hold
#' every draw of a refitted cell.
#' @param tables Collated tables, as read with `read_collated()`; NULL entries
#'   are skipped. The refitted `ecxll5` cell of every design these hold is
#'   added, so pass only Part 4's and the log-axis tables: Part 5's hold
#'   `R15_r2_p70` but never had an `ecxll5` cell.
#' @param partial TRUE for pilots only: report what is missing instead of stopping.
#' @return A list of `cells`, `draws`, `diag` and `ranks`.
#' @noRd
read_stored_sbc <- function(design, tables, designs, partial = FALSE,
                            path = "data/recfit/recfit_tables.rds") {
  tables <- Filter(Negate(is.null), tables)
  pick <- function(t, part) {
    d <- t[[part]]
    if (!NROW(d)) return(NULL)
    d <- d[d$design %in% designs, , drop = FALSE]
    d[!grepl("__ecxll5$", d$cell), , drop = FALSE]
  }
  out <- lapply(c(cells = "sbc_cells", draws = "sbc_draws", diag = "sbc_diag",
                  ranks = "sbc_ranks"), function(part) {
    dplyr::bind_rows(lapply(tables, pick, part = part))
  })
  stored_ll5 <- unique(unlist(lapply(tables, function(t) {
    cl <- c(t$sbc_ranks$cell, t$sbc_cells$cell)
    cl[grepl("__ecxll5$", cl) & sub("__ecxll5$", "", cl) %in% designs]
  })))
  norefit <- setdiff(stored_ll5, guard_ecxll5_cells)
  if (length(norefit)) {
    stop("stored ecxll5 SBC cells with no refit, so not reported: ",
         paste(norefit, collapse = ", "), call. = FALSE)
  }
  held <- unique(out$ranks$design)
  want <- intersect(guard_ecxll5_cells, paste0(held, "__ecxll5"))
  if (!length(want)) return(out)
  if (!file.exists(path)) {
    if (!partial) {
      stop(path, " is not collated yet; the ecxll5 cells ", paste(want, collapse = ", "),
           " are read from it", call. = FALSE)
    }
    message(path, " is not collated yet; ", paste(want, collapse = ", "), " left out")
    return(out)
  }
  rf <- read_collated(path, design)
  cl <- recfit_sbc_cells(design)
  cl <- cl[cl$cell %in% want, ]
  guard_complete(rf$sbc_draws$cell[rf$sbc_draws$cell %in% want],
                 rf$sbc_draws$i[rf$sbc_draws$cell %in% want],
                 stats::setNames(cl$n_draws, cl$cell), partial, "ecxll5 SBC cells in data/recfit")
  add <- function(d) d[d$cell %in% want, , drop = FALSE]
  out$cells <- dplyr::bind_rows(out$cells, add(rf$sbc_cells))
  out$draws <- dplyr::bind_rows(out$draws, add(rf$sbc_draws))
  out$diag <- dplyr::bind_rows(out$diag, add(rf$sbc_diag))
  out$ranks <- dplyr::bind_rows(out$ranks, add(rf$sbc_ranks))
  out
}
