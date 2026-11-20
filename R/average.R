#' The estimates computed for every equation and model average
#' @noRd
estimate_names <- function() c("ne", "nsec", "ec10", "ec50")

#' The scale on which estimates are reported
#'
#' A predictor held in a `log_conc` column, with
#' `log_conc = log1p(conc / offset)`, is reported on the concentration scale
#' through the inverse `offset * expm1(z)`, with the offset recovered from
#' `conc` in the fit data or in the set's `retained_data`. Where neither holds
#' `conc`, the inverse is `expm1(z)`, a concentration in units of the offset,
#' which gives the same values once divided by `conc_scale`. Any other
#' predictor is reported on its recorded scale, which is what the estimators
#' return by default.
#'
#' @param x A `bayesmanecfit` or a `bayesnecfit`.
#' @return A list of `xform` (a function, or `NULL` for the default),
#'   `x_fit` (`"log1p"` or `"recorded"`), `offset` (or `NA`) and `conc_scale`,
#'   the highest tested concentration on the reporting scale.
#' @noRd
reporting_scale <- function(x) {
  fit <- equation_fits(x)[[1]]
  formula <- if (inherits(x, "bayesmanecfit")) {
    x$mod_fits[[1]]$bayesnecformula
  } else {
    x$bayesnecformula
  }
  dat <- fit$data
  x_var <- attr(stats::model.frame(formula, data = dat), "bnec_pop")[["x_var"]]
  kept <- x$retained_data
  if (!"conc" %in% names(dat) && "conc" %in% names(kept) &&
        nrow(kept) == nrow(dat)) {
    dat$conc <- kept$conc
  }
  if (identical(x_var, "log_conc") && !"conc" %in% names(dat)) {
    return(list(
      xform = expm1, x_fit = "log1p", offset = NA_real_,
      conc_scale = expm1(max(dat$log_conc))
    ))
  }
  if (identical(x_var, "log_conc")) {
    pos <- dat$conc > 0
    offset <- stats::median(dat$conc[pos] / expm1(dat$log_conc[pos]))
    if (!isTRUE(all.equal(log1p(dat$conc / offset), dat$log_conc))) {
      stop("log_conc is not log1p(conc / offset) for one offset.",
           call. = FALSE)
    }
    return(list(
      xform = function(z) offset * expm1(z), x_fit = "log1p",
      offset = offset, conc_scale = max(dat$conc)
    ))
  }
  rec <- intersect(all.vars(str2lang(x_var)), names(dat))
  if (length(rec) != 1) {
    stop("Cannot identify the recorded predictor of ", x_var, ".",
         call. = FALSE)
  }
  list(xform = NULL, x_fit = "recorded", offset = NA_real_,
       conc_scale = max(dat[[rec]]))
}

#' Posterior draws of the four estimates for one equation
#'
#' Calls the estimators as `ecx.bayesmanecfit()`, `nsec.bayesmanecfit()` and
#' `nec.bayesmanecfit()` call them for each equation of a set, at package
#' defaults, so that mixing these draws reproduces the model average. `ne` is
#' the draw `nec()` mixes: the `nec` parameter of a monotone threshold
#' equation, otherwise the NSEC stored when the set was expanded.
#'
#' @param x A `bayesmanecfit`, or a `bayesnecfit`.
#' @param model The equation to read from a `bayesmanecfit`; ignored for a
#'   `bayesnecfit`.
#' @param xform The `xform` from `reporting_scale()`.
#' @return A list of `model`, `draws` (a named list of numeric vectors, each
#'   with its `"censored"` record), `ne_type` (`"NEC"` or `"NSEC"`), `lpd`
#'   (the pointwise LOO elpd), `ndraws` and `notes` (warnings raised).
#' @noRd
equation_estimates <- function(x, model = NULL, xform = NULL) {
  notes <- character()
  quiet <- function(expr) {
    withCallingHandlers(
      suppressMessages(expr),
      warning = function(w) {
        notes <<- c(notes, conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    )
  }
  eq <- if (inherits(x, "bayesmanecfit")) {
    quiet(bayesnec:::pull_equation(x, model))
  } else {
    x
  }
  keep <- function(v) {
    out <- as.numeric(v)
    attr(out, "censored") <- attr(v, "censored")
    out
  }
  draws <- list(
    ne = keep(quiet(bayesnec:::necfit_ne(eq, posterior = TRUE,
                                         xform = xform))),
    nsec = keep(quiet(bayesnec::nsec(eq, posterior = TRUE, xform = xform))),
    ec10 = keep(quiet(bayesnec::ecx(eq, ecx_val = 10, posterior = TRUE,
                                    xform = xform))),
    ec50 = keep(quiet(bayesnec::ecx(eq, ecx_val = 50, posterior = TRUE,
                                    xform = xform)))
  )
  loo_crit <- eq$fit$criteria$loo
  if (is.null(loo_crit)) {
    stop("No LOO criterion on ", eq$model, ".", call. = FALSE)
  }
  list(
    model = eq$model,
    draws = draws,
    ne_type = if (bayesnec:::sampled_nec_is_no_effect(eq$model, eq$fit)) {
      "NEC"
    } else {
      "NSEC"
    },
    lpd = loo_crit$pointwise[, "elpd_loo"],
    ndraws = brms::ndraws(eq$fit),
    notes = unique(notes)
  )
}

#' The weighting method and arguments a set is reweighted with
#'
#' Resolved as `amend()` resolves them: the method recorded on the set, and
#' pseudo-BMA with the `loo` defaults (a Bayesian bootstrap) where none is
#' recorded.
#'
#' @param x A `bayesmanecfit` or a `bayesnecfit`.
#' @return A list of `method` and `args`.
#' @noRd
weight_controls <- function(x) {
  fam <- equation_fits(x)[[1]]$family$family
  old <- bayesnec:::fit_weights_method(x)
  lc <- bayesnec:::recorded_expand_args(list(x), method = old,
                                        fam_tag = fam)$loo_controls
  lc <- bayesnec:::define_loo_controls(lc, fam)
  if (!identical(lc$leave_out, "group")) {
    stop("Only the default leave_out is supported.", call. = FALSE)
  }
  w <- lc$weights
  method <- w$method
  w$method <- NULL
  list(
    method = method,
    args = w[intersect(names(w), bayesnec:::weight_control_names()[[method]])]
  )
}

#' Model weights over a set of equations
#'
#' Pseudo-BMA with a Bayesian bootstrap draws from the global RNG, so the
#' caller sets the seed.
#'
#' @param est A named list of `equation_estimates()` results.
#' @param models The equations to weight.
#' @param ctl The result of `weight_controls()`.
#' @return A named numeric vector of weights.
#' @noRd
set_weights <- function(est, models, ctl) {
  lpd <- do.call(cbind, lapply(est[models], function(e) e$lpd))
  colnames(lpd) <- models
  fun <- if (identical(ctl$method, "pseudobma")) {
    loo::pseudobma_weights
  } else {
    loo::stacking_weights
  }
  w <- do.call(fun, c(list(lpd_point = lpd), ctl$args))
  stats::setNames(as.numeric(w), models)
}

#' Mix per-equation draws at a draw index
#'
#' @param est A named list of `equation_estimates()` results.
#' @param index A named list of integer draw positions, one per equation.
#' @param what One of `estimate_names()`.
#' @return The mixed draws, with the combined `"censored"` record.
#' @noRd
mix_draws <- function(est, index, what) {
  models <- names(index)[lengths(index) > 0L]
  parts <- lapply(models, function(m) {
    v <- est[[m]]$draws[[what]]
    idx <- index[[m]]
    out <- as.numeric(v)[idx]
    attr(out, "censored") <- bayesnec:::subset_censoring(
      attr(v, "censored"), idx
    )
    out
  })
  vals <- unlist(lapply(parts, as.numeric))
  attr(vals, "censored") <- bayesnec:::concat_censoring(
    lapply(parts, attr, "censored"), vapply(parts, length, integer(1)), vals
  )
  vals
}

#' Summarise draws as the estimators summarise them
#'
#' @param v Draws with an optional `"censored"` record.
#' @return A named numeric vector: `q50`, `q025`, `q975` and `p_cens`, the
#'   share of draws censored at either end.
#' @noRd
summarise_draws <- function(v) {
  cens <- attr(v, "censored")
  q <- bayesnec:::summarise_censored(v, c(0.5, 0.025, 0.975), cens)
  p_cens <- if (is.null(cens)) 0 else mean(cens$above | cens$below)
  c(q50 = unname(q[1]), q025 = unname(q[2]), q975 = unname(q[3]),
    p_cens = p_cens)
}

#' Summaries of the four estimates at a draw index
#'
#' @param est A named list of `equation_estimates()` results.
#' @param index A named list of draw positions.
#' @return A one-row data frame of `<estimate>_<summary>` columns and
#'   `ne_nsec_share`, the share of mixed `ne` draws from NSEC-type equations.
#' @noRd
summarise_mixture <- function(est, index) {
  vals <- unlist(lapply(estimate_names(), function(what) {
    s <- summarise_draws(mix_draws(est, index, what))
    stats::setNames(s, paste(what, names(s), sep = "_"))
  }))
  n <- lengths(index)
  nsec_type <- vapply(names(index), function(m) {
    identical(est[[m]]$ne_type, "NSEC")
  }, logical(1))
  out <- as.data.frame(as.list(vals))
  out$ne_nsec_share <- sum(n[nsec_type]) / sum(n)
  out
}

#' The weighted draw index over a passing set, as `amend()` builds it
#'
#' Sets the seed, computes the weights, then draws the index seed from the
#' RNG, in the order `expand_manec()` does. With the same seed set before
#' `amend(x, drop = failed)`, the two give the same weights and index.
#'
#' @param est A named list of `equation_estimates()` results.
#' @param models The passing equations, at least two.
#' @param ctl The result of `weight_controls()`.
#' @param seed The seed set before the weights are drawn.
#' @return A list of `wi`, `draw_seed` and `index`.
#' @noRd
reweighted_index <- function(est, models, ctl, seed) {
  set.seed(seed)
  wi <- set_weights(est, models, ctl)
  draw_seed <- sample.int(.Machine$integer.max, 1)
  counts <- vapply(est[models], function(e) e$ndraws, numeric(1))
  index <- bayesnec:::weighted_draw_index(
    models, min(counts), data.frame(wi = wi, row.names = models),
    draw_seed, counts
  )
  list(wi = wi, draw_seed = draw_seed, index = index)
}

#' The weights and draw index stored on a fit
#'
#' @param x A `bayesmanecfit` or a `bayesnecfit`.
#' @return A list of `wi` (named) and `index`, as `ecx()` reads them.
#' @noRd
stored_index <- function(x) {
  if (inherits(x, "bayesnecfit")) {
    return(list(
      wi = stats::setNames(1, x$model),
      index = stats::setNames(list(seq_len(brms::ndraws(x$fit))), x$model)
    ))
  }
  models <- names(x$mod_fits)
  list(
    wi = stats::setNames(x$mod_stats[models, "wi"], models),
    index = bayesnec:::pull_draw_index(x, models, x$sample_size)
  )
}

#' Model averages under each divergence rule
#'
#' A rule that drops nothing reuses the stored weights and draw index, so it
#' returns what `ecx()`, `nsec()` and `nec()` return on `x`. A rule that drops
#' equations is reweighted as `amend(x, drop = failed)` would reweight it
#' after `set.seed(seeds[rule])`. One passing equation gives its own draws.
#'
#' @param x The fit the estimates were computed from.
#' @param est A named list of `equation_estimates()` results, one per equation.
#' @param tab A table from `sampling_table()`.
#' @param seeds A named numeric vector of seeds, one per rule.
#' @param rules A table from `divergence_rules()`.
#' @return A data frame, one row per rule: `rule`, `status`, `n_eq`,
#'   `n_pass`, `weight_removed`, `models_dropped`, `seed`, `draw_seed`, and
#'   the columns of `summarise_mixture()`.
#' @noRd
rule_averages <- function(x, est, tab, seeds, rules = divergence_rules()) {
  stored <- stored_index(x)
  # Only a set is ever reweighted; a bayesnecfit has nothing to reweight.
  ctl <- if (inherits(x, "bayesmanecfit")) weight_controls(x)
  verdicts <- apply_rules(tab, rules)
  rows <- lapply(rules$rule, function(r) {
    pass <- verdicts[[r]]$pass
    fail <- verdicts[[r]]$fail
    head <- data.frame(
      rule = r, status = "ok", n_eq = nrow(tab), n_pass = length(pass),
      weight_removed = sum(stored$wi[fail]),
      models_dropped = paste(fail, collapse = ","),
      seed = NA_real_, draw_seed = NA_real_, stringsAsFactors = FALSE
    )
    if (length(pass) == 0) {
      head$status <- "all_failed"
      return(head)
    }
    if (length(fail) == 0) {
      index <- stored$index
    } else if (length(pass) == 1) {
      head$status <- "single"
      index <- stats::setNames(list(seq_len(est[[pass]]$ndraws)), pass)
    } else {
      rw <- reweighted_index(est, pass, ctl, seeds[[r]])
      head$seed <- seeds[[r]]
      head$draw_seed <- rw$draw_seed
      index <- rw$index
    }
    cbind(head, summarise_mixture(est, index))
  })
  dplyr::bind_rows(rows)
}

#' Variation of the unscreened average over weight seeds
#'
#' @param x The fit; `est` as for `rule_averages()`.
#' @param seeds The seeds, one per repetition.
#' @return A list of `weights` (long: `seed`, `model`, `wi`) and
#'   `estimates` (one row per seed, as `summarise_mixture()`).
#' @noRd
weight_noise <- function(x, est, seeds) {
  models <- names(est)
  if (length(models) < 2) {
    return(NULL)
  }
  ctl <- weight_controls(x)
  runs <- lapply(seeds, function(s) {
    rw <- reweighted_index(est, models, ctl, s)
    list(
      weights = data.frame(seed = s, model = models, wi = unname(rw$wi),
                           stringsAsFactors = FALSE),
      estimates = cbind(data.frame(seed = s), summarise_mixture(est, rw$index))
    )
  })
  list(
    weights = dplyr::bind_rows(lapply(runs, `[[`, "weights")),
    estimates = dplyr::bind_rows(lapply(runs, `[[`, "estimates"))
  )
}
