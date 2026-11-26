# Estimates and model averages of Part 2 under each divergence rule, read from
# the stored fits. Calls the shared core in R/rules.R and R/average.R, and adds
# `ec50r`, the EC50 under type = "range", whose truth is finite.

#' True ECx of a scenario under `type = "range"`
#'
#' `ecx(type = "range")` measures from the mean at the control towards the
#' lowest mean the curve predicts over the tested range, here [0, 1].
#'
#' @param spec A scenario list.
#' @return A number.
#' @noRd
part2_true_ecx_range <- function(spec, ecx_val = 50, upper = 1) {
  f <- function(x) part2_mean(x, spec)
  control <- f(0)
  lowest <- min(f(upper), stats::optimize(f, c(0, upper))$objective)
  target <- control - (control - lowest) * ecx_val / 100
  stats::uniroot(function(x) f(x) - target, c(0, upper), tol = 1e-12)$root
}

#' True values of every scored estimate
#' @noRd
part2_truth_all <- function(spec) {
  c(part2_truth(spec), ec50r = part2_true_ecx_range(spec))
}

#' Draws of the range EC50 of one equation, with their censoring record
#' @noRd
part2_range_draws <- function(eq, xform = NULL) {
  v <- suppressWarnings(suppressMessages(
    bayesnec::ecx(eq, ecx_val = 50, type = "range", posterior = TRUE,
                  xform = xform)
  ))
  out <- as.numeric(v)
  attr(out, "censored") <- attr(v, "censored")
  out
}

#' `equation_estimates()` plus the range EC50, for one equation
#'
#' @param eq A `bayesnecfit`: a single fit, or one pulled from a set with
#'   `bayesnec:::pull_equation()`.
#' @noRd
part2_equation_estimates <- function(eq, xform = NULL) {
  e <- equation_estimates(eq, xform = xform)
  e$draws$ec50r <- part2_range_draws(eq, xform)
  e
}

#' Estimates of every equation of a fit, over `cores` processes
#' @noRd
part2_all_estimates <- function(x, xform = NULL, cores = 1) {
  if (inherits(x, "bayesnecfit")) {
    return(stats::setNames(list(part2_equation_estimates(x, xform)), x$model))
  }
  models <- names(x$mod_fits)
  res <- parallel::mclapply(models, function(m) {
    eq <- suppressWarnings(suppressMessages(bayesnec:::pull_equation(x, m)))
    part2_equation_estimates(eq, xform)
  }, mc.cores = cores, mc.preschedule = FALSE)
  bad <- vapply(res, function(r) inherits(r, "try-error") || is.null(r),
                logical(1))
  if (any(bad)) {
    stop("estimates failed for ", paste(models[bad], collapse = ", "), ": ",
         paste(unique(vapply(res[bad], as.character, "")), collapse = "; "),
         call. = FALSE)
  }
  stats::setNames(res, models)
}

#' Summary of the five estimates of one equation's own draws
#' @noRd
part2_equation_summary <- function(e) {
  s <- summarise_draws(e$draws$ec50r)
  cbind(equation_summary(e),
        as.data.frame(as.list(stats::setNames(s, paste0("ec50r_", names(s))))))
}

#' Seeds of the reweighted averages of one replicate and route, one per rule
#' @noRd
part2_avg_seeds <- function(spec, rep, route_i, rules = divergence_rules()) {
  stats::setNames(5e8 + spec$index * 1e5 + rep * 100 + route_i * 10 +
                    seq_len(nrow(rules)), rules$rule)
}

#' The draw index a row of `rule_averages()` used
#'
#' Rebuilds it as `rule_averages()` does: the stored index where the rule
#' drops nothing, the one equation's own draws where one passes, otherwise
#' `reweighted_index()` at the row's seed, whose draw seed must match.
#' @noRd
part2_rule_index <- function(x, est, tab, row, ctl) {
  if (identical(row$status, "all_failed")) return(NULL)
  dropped <- if (nzchar(row$models_dropped)) {
    strsplit(row$models_dropped, ",", fixed = TRUE)[[1]]
  } else {
    character()
  }
  if (!length(dropped)) return(stored_index(x)$index)
  pass <- setdiff(tab$model, dropped)
  if (identical(row$status, "single")) {
    return(stats::setNames(list(seq_len(est[[pass]]$ndraws)), pass))
  }
  rw <- reweighted_index(est, pass, ctl, row$seed)
  if (!isTRUE(all.equal(rw$draw_seed, row$draw_seed))) {
    stop("the rebuilt draw index of rule ", row$rule, " does not match",
         call. = FALSE)
  }
  rw$index
}

#' Model averages under each rule, with the range EC50
#' @noRd
part2_rule_averages <- function(x, est, tab, seeds,
                                rules = divergence_rules()) {
  avg <- rule_averages(x, est, tab, seeds, rules)
  ctl <- if (inherits(x, "bayesmanecfit")) weight_controls(x)
  extra <- lapply(seq_len(nrow(avg)), function(i) {
    index <- part2_rule_index(x, est, tab, avg[i, ], ctl)
    s <- if (is.null(index)) {
      c(q50 = NA_real_, q025 = NA_real_, q975 = NA_real_, p_cens = NA_real_)
    } else {
      summarise_draws(mix_draws(est, index, "ec50r"))
    }
    as.data.frame(as.list(stats::setNames(s, paste0("ec50r_", names(s)))))
  })
  cbind(avg, dplyr::bind_rows(extra))
}

#' Per-equation table and rule averages of one fitted set or single fit
#'
#' @param keep_lpd Also return `lpd`: each equation's pointwise LOO elpd and
#'   number of draws, from which the weights of a rule can be rebuilt.
#' @noRd
part2_average_fit <- function(x, seeds, cores = 1,
                              rules = divergence_rules(), keep_lpd = FALSE) {
  scale <- reporting_scale(x)
  if (!isTRUE(all.equal(scale$conc_scale, 1))) {
    stop("the fit is not on the normalised concentration scale", call. = FALSE)
  }
  tab <- sampling_table(x)
  est <- part2_all_estimates(x, scale$xform, cores)
  est <- est[tab$model]
  wi <- stored_index(x)$wi
  eq <- cbind(
    tab,
    data.frame(wi_full = unname(wi[tab$model]),
               ne_type = vapply(est, `[[`, "", "ne_type"),
               stringsAsFactors = FALSE),
    dplyr::bind_rows(lapply(est, part2_equation_summary))
  )
  for (r in rules$rule) {
    eq[[paste0("pass_", r)]] <- passes_rule(tab, rules$div_max[rules$rule == r])
  }
  rownames(eq) <- NULL
  out <- list(eq = eq, avg = part2_rule_averages(x, est, tab, seeds, rules),
              notes = unique(unlist(lapply(est, `[[`, "notes"))))
  if (keep_lpd) out$lpd <- lapply(est, `[`, c("lpd", "ndraws"))
  out
}

#' Arm B: averages of one replicate for both routes
#'
#' The refit route reads the refitted set, or the primary set where the refit
#' task refitted nothing. A route whose fitting task has not finished is
#' recorded as missing.
#' @noRd
part2_average_b <- function(spec, rep, root, cores = 1) {
  p <- part2_paths(root, spec$scenario, rep)
  out_path <- file.path(root, "average", spec$scenario,
                        sprintf("rep_%03d.rds", rep))
  if (file.exists(out_path)) return(invisible("skipped"))
  t0 <- proc.time()[["elapsed"]]
  routes <- list()
  for (route_i in 1:2) {
    route <- c("primary", "refit")[route_i]
    sum_path <- if (route == "primary") p$sum_primary else p$sum_refit
    if (!file.exists(sum_path)) {
      routes[[route]] <- list(status = "missing")
      next
    }
    s <- readRDS(sum_path)
    # With nothing refitted the refit route is the primary set, so it takes
    # the primary averages rather than new bootstrap weights.
    if (route == "refit" && !length(s$refitted) &&
          identical(routes$primary$status, "ok")) {
      routes$refit <- routes$primary
      routes$refit$refitted <- character()
      next
    }
    fit_path <- if (route == "refit" && length(s$refitted)) p$fit_refit else p$fit_primary
    x <- readRDS(fit_path)
    a <- part2_average_fit(x, part2_avg_seeds(spec, rep, route_i), cores)
    a$eq$stage <- if (route == "refit") {
      ifelse(a$eq$model %in% s$refitted, "refit", "primary")
    } else {
      "primary"
    }
    routes[[route]] <- c(list(status = "ok", refitted = s$refitted), a)
  }
  bind <- function(part) {
    dplyr::bind_rows(lapply(names(routes), function(r) {
      x <- routes[[r]][[part]]
      if (is.null(x)) return(NULL)
      cbind(route = r, x, stringsAsFactors = FALSE)
    }))
  }
  out <- list(
    arm = "B", scenario = spec$scenario, rep = rep, seed = part2_seed(spec, rep),
    truth = part2_truth_all(spec),
    status = vapply(routes, `[[`, "", "status"),
    eq = bind("eq"), avg = bind("avg"),
    notes = unique(unlist(lapply(routes, `[[`, "notes"))),
    seconds = proc.time()[["elapsed"]] - t0, session = part2_session()
  )
  part2_save(out, out_path)
  invisible("done")
}

#' Arm A: estimates and rule verdicts of each stored fit of one replicate
#' @noRd
part2_average_a <- function(spec, rep, root, cores = 1) {
  p <- part2_paths(root, spec$scenario, rep)
  out_path <- file.path(root, "average", spec$scenario,
                        sprintf("rep_%03d.rds", rep))
  if (file.exists(out_path)) return(invisible("skipped"))
  if (!file.exists(p$sum_primary)) return(invisible("missing"))
  t0 <- proc.time()[["elapsed"]]
  stages <- c(primary = p$fit_primary, refit = p$fit_refit)
  stages <- stages[file.exists(stages)]
  res <- parallel::mclapply(names(stages), function(st) {
    x <- readRDS(stages[[st]])
    tab <- sampling_table(x)
    e <- part2_equation_estimates(x)
    eq <- cbind(stage = st, tab, part2_equation_summary(e),
                stringsAsFactors = FALSE)
    for (r in divergence_rules()$rule) {
      eq[[paste0("pass_", r)]] <- passes_rule(
        tab, divergence_rules()$div_max[divergence_rules()$rule == r]
      )
    }
    list(eq = eq, notes = e$notes)
  }, mc.cores = min(cores, length(stages)), mc.preschedule = FALSE)
  bad <- vapply(res, function(r) inherits(r, "try-error"), logical(1))
  if (any(bad)) stop(as.character(res[[which(bad)[1]]]), call. = FALSE)
  out <- list(
    arm = "A", scenario = spec$scenario, rep = rep, seed = part2_seed(spec, rep),
    truth = part2_truth_all(spec),
    eq = dplyr::bind_rows(lapply(res, `[[`, "eq")),
    notes = unique(unlist(lapply(res, `[[`, "notes"))),
    seconds = proc.time()[["elapsed"]] - t0, session = part2_session()
  )
  part2_save(out, out_path)
  invisible("done")
}
