# Stacking weights for stored model sets (stacking).
#
# Reads the decline sets already fitted at two plateau designs, both routes,
# and averages each one under the rules twice: with pseudo-BMA weights as the
# pipeline did (which reproduces its results), and with stacking weights from
# loo::stacking_weights() on the same pointwise LOO elpd, recomputed over the
# equations each rule retains. Nothing is refitted.

#' The stored pipeline scenarios read by the stacking check
#'
#' `source` is the scratch directory holding the fits; `layout` says whose
#' file names it uses (Part 2's or Part 3's).
#' @noRd
stacking_scenarios <- function() {
  data.frame(
    scenario = c("B_T1", "B_T2", "T1_geo_r3_p70_log", "T2_geo_r3_p70_log"),
    cell = c("R15_r2_p70", "R15_r2_p70", "geo_r3_p70_log", "geo_r3_p70_log"),
    truth = c("T1", "T2", "T1", "T2"),
    source = c("part2/armB", "part2/armB", "logaxis", "logaxis"),
    layout = c("part2", "part2", "part3", "part3"),
    stringsAsFactors = FALSE
  )
}

#' The six equations of the decline set with a lower asymptote
#' @noRd
stacking_lower <- c("nec4param", "ecx4param", "ecxll4", "ecxll5", "ecxwb1", "ecxwb2")

#' Scenario list of a stored scenario
#' @noRd
stacking_spec <- function(design, row) {
  if (identical(row$layout, "part2")) part2_scenario(design, row$scenario) else
    logaxis_scenario(design, row$scenario)
}

#' Stored files of one dataset
#'
#' `done` is the file the pipeline writes last for the dataset, so both fits
#' are complete where it exists.
#' @noRd
stacking_paths <- function(divsens, row, rep) {
  root <- file.path(divsens, row$source)
  if (identical(row$layout, "part2")) {
    p <- part2_paths(root, row$scenario, rep)
    list(primary = p$fit_primary, refit = p$fit_refit, done = p$sum_refit)
  } else {
    p <- part3_paths(root, row$scenario, rep)
    list(primary = p$fit_primary, refit = p$fit_refit, done = p$out)
  }
}

#' Seeds of the stacking draw indices, one per rule
#'
#' Stacking weights take no random numbers, so these seeds set only the draw
#' index. They are the pseudo-BMA seeds plus 1e8, a range no other seed of the
#' compendium uses.
#' @noRd
stacking_seeds <- function(spec, rep, route_i, rules = part3_rules()) {
  part3_avg_seeds(spec, rep, route_i, rules) + 1e8
}

#' Weighting controls for loo::stacking_weights() at its defaults
#' @noRd
stacking_controls <- function() list(method = "stacking", args = list())

#' Range EC50 summary at a draw index, as part2_rule_averages() adds it
#' @noRd
stacking_ec50r <- function(est, index) {
  s <- if (is.null(index)) {
    c(q50 = NA_real_, q025 = NA_real_, q975 = NA_real_, p_cens = NA_real_)
  } else {
    summarise_draws(mix_draws(est, index, "ec50r"))
  }
  as.data.frame(as.list(stats::setNames(s, paste0("ec50r_", names(s)))))
}

#' Model averages under each rule with stacking weights
#'
#' Every rule is reweighted over the equations it retains, the rule that drops
#' nothing included. `weight_removed` is the full set's stacking weight on the
#' dropped equations, and `w_lower` the weight the average gives to the six
#' lower-asymptote equations.
#' @noRd
stacking_rule_averages <- function(est, tab, seeds, rules = part3_rules()) {
  ctl <- stacking_controls()
  full <- set_weights(est, tab$model, ctl)
  verdicts <- apply_rules(tab, rules)
  rows <- lapply(rules$rule, function(r) {
    pass <- verdicts[[r]]$pass
    fail <- verdicts[[r]]$fail
    head <- data.frame(rule = r, status = "ok", n_eq = nrow(tab), n_pass = length(pass),
                       weight_removed = sum(full[fail]),
                       models_dropped = paste(fail, collapse = ","),
                       seed = NA_real_, draw_seed = NA_real_, w_lower = NA_real_,
                       stringsAsFactors = FALSE)
    if (!length(pass)) {
      head$status <- "all_failed"
      return(cbind(head, stacking_ec50r(est, NULL)))
    }
    if (length(pass) == 1L) {
      head$status <- "single"
      index <- stats::setNames(list(seq_len(est[[pass]]$ndraws)), pass)
      wi <- stats::setNames(1, pass)
    } else {
      rw <- reweighted_index(est, pass, ctl, seeds[[r]])
      head$seed <- seeds[[r]]
      head$draw_seed <- rw$draw_seed
      index <- rw$index
      wi <- rw$wi
    }
    head$w_lower <- sum(wi[names(wi) %in% stacking_lower])
    cbind(head, summarise_mixture(est, index), stacking_ec50r(est, index))
  })
  list(avg = dplyr::bind_rows(rows), full = full)
}

#' Weight on the lower-asymptote equations in each pseudo-BMA average
#'
#' Rebuilds the weights `part2_rule_averages()` used: the stored weights where
#' a rule drops nothing, otherwise `set_weights()` after the row's seed, as
#' `reweighted_index()` draws them.
#' @noRd
stacking_pbma_lower <- function(x, est, avg) {
  stored <- stored_index(x)$wi
  ctl <- weight_controls(x)
  vapply(seq_len(nrow(avg)), function(i) {
    row <- avg[i, ]
    if (identical(row$status, "all_failed")) return(NA_real_)
    dropped <- if (nzchar(row$models_dropped)) {
      strsplit(row$models_dropped, ",", fixed = TRUE)[[1]]
    } else {
      character()
    }
    # In the order of `est`, which is the order rule_averages() weighted.
    pass <- setdiff(names(est), dropped)
    wi <- if (!length(dropped)) {
      stored
    } else if (length(pass) == 1L) {
      stats::setNames(1, pass)
    } else {
      set.seed(row$seed)
      set_weights(est, pass, ctl)
    }
    sum(wi[names(wi) %in% stacking_lower])
  }, numeric(1))
}

#' Both weightings of one stored set
#' @noRd
stacking_route <- function(x, spec, rep, route_i, cores = 1, rules = part3_rules()) {
  scale <- reporting_scale(x)
  if (!isTRUE(all.equal(scale$conc_scale, 1))) {
    stop("the fit is not on the normalised concentration scale", call. = FALSE)
  }
  tab <- sampling_table(x)
  est <- part2_all_estimates(x, scale$xform, cores)[tab$model]
  pbma <- part2_rule_averages(x, est, tab, part3_avg_seeds(spec, rep, route_i, rules),
                              rules)
  pbma$w_lower <- stacking_pbma_lower(x, est, pbma)
  stk <- stacking_rule_averages(est, tab, stacking_seeds(spec, rep, route_i, rules), rules)
  eq <- cbind(tab, wi_pbma = unname(stored_index(x)$wi[tab$model]),
              wi_stack = unname(stk$full[tab$model]),
              lower = tab$model %in% stacking_lower, stringsAsFactors = FALSE)
  for (r in rules$rule) {
    eq[[paste0("pass_", r)]] <- passes_rule(tab, rules$div_max[rules$rule == r])
  }
  avg <- dplyr::bind_rows(cbind(method = "pseudobma", pbma, stringsAsFactors = FALSE),
                          cbind(method = "stacking", stk$avg, stringsAsFactors = FALSE))
  list(eq = eq, avg = avg)
}

#' Stacking check of one stored dataset, both routes
#'
#' A route whose refit file does not exist refitted nothing and is the primary
#' set. Writes `<out_root>/out/<scenario>/rep_NNN.rds`. Stops if the
#' pipeline has not finished the dataset, so that the task fails visibly.
#' @noRd
stacking_run_rep <- function(row, spec, rep, divsens, out_root, cores = 1,
                             rules = part3_rules()) {
  out_path <- file.path(out_root, "out", row$scenario, sprintf("rep_%03d.rds", rep))
  if (file.exists(out_path)) return(invisible("skipped"))
  pa <- stacking_paths(divsens, row, rep)
  if (!file.exists(pa$done)) {
    stop("the stored set of ", row$scenario, " dataset ", rep, " is not complete: ",
         pa$done, call. = FALSE)
  }
  t0 <- proc.time()[["elapsed"]]
  routes <- list(primary = stacking_route(readRDS(pa$primary), spec, rep, 1, cores, rules))
  refitted <- file.exists(pa$refit)
  routes$refit <- if (refitted) {
    stacking_route(readRDS(pa$refit), spec, rep, 2, cores, rules)
  } else {
    routes$primary
  }
  bind <- function(part) {
    dplyr::bind_rows(lapply(names(routes), function(r) {
      cbind(route = r, routes[[r]][[part]], stringsAsFactors = FALSE)
    }))
  }
  out <- list(scenario = row$scenario, cell = row$cell, truth_label = row$truth,
              rep = rep, index = spec$index, truth = part2_truth_all(spec),
              refit_file = refitted, eq = bind("eq"), avg = bind("avg"),
              seconds = proc.time()[["elapsed"]] - t0, session = part2_session())
  part2_save(out, out_path)
  invisible("done")
}
