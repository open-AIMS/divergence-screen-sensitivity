# Per-replicate summaries of Part 2: diagnostics and estimates of each equation.
# Model averages under each rule are computed later from the stored fits, by the
# shared code in R/average.R.

#' The brmsfit of each equation of a fit
#' @noRd
part2_brmsfits <- function(fit) {
  if (inherits(fit, "bayesmanecfit")) {
    stats::setNames(lapply(fit$success_models, function(m) fit$mod_fits[[m]]$fit),
                    fit$success_models)
  } else {
    stats::setNames(list(fit$fit), fit$model)
  }
}

#' Sampler diagnostics and settings of each equation
#'
#' `check_sampling()` with `divergence_cutoff = Inf` reports the divergent
#' transitions without failing any equation on them, so the rules can be
#' applied afterwards; the production commit refuses a cutoff of 1 or more.
#' `sample_s` is the longest chain's warm-up plus sampling time.
#'
#' @param fit A `bayesnecfit` or `bayesmanecfit`.
#' @return A data frame, one row per equation.
#' @noRd
part2_diagnostics <- function(fit) {
  tab <- bayesnec::check_sampling(fit, divergence_cutoff = Inf)
  fits <- part2_brmsfits(fit)[tab$model]
  arg <- function(f, name) {
    a <- f$fit@stan_args[[1]]
    v <- if (name %in% c("adapt_delta", "max_treedepth")) a$control[[name]] else a[[name]]
    if (is.null(v)) NA_real_ else as.numeric(v)
  }
  elapsed <- function(f) {
    e <- tryCatch(rstan::get_elapsed_time(f$fit), error = function(e) NULL)
    if (is.null(e)) NA_real_ else max(rowSums(e))
  }
  wi <- if (inherits(fit, "bayesmanecfit")) {
    fit$mod_stats$wi[match(tab$model, fit$mod_stats$model)]
  } else {
    1
  }
  out <- data.frame(
    model = tab$model,
    n_div = tab$n_divergent,
    ndraws = vapply(fits, brms::ndraws, numeric(1)),
    max_rhat = tab$max_rhat,
    min_ess = tab$min_ess,
    wi_full = wi,
    adapt_delta = vapply(fits, arg, numeric(1), "adapt_delta"),
    max_treedepth = vapply(fits, arg, numeric(1), "max_treedepth"),
    iter = vapply(fits, arg, numeric(1), "iter"),
    warmup = vapply(fits, arg, numeric(1), "warmup"),
    thin = vapply(fits, arg, numeric(1), "thin"),
    sample_s = vapply(fits, elapsed, numeric(1)),
    stringsAsFactors = FALSE
  )
  out$div_ratio <- out$n_div / out$ndraws
  rownames(out) <- NULL
  out
}

#' Median and central 95% interval of draws that may be censored
#'
#' Censored draws are `Inf` or `-Inf`. Where any is present the quantiles are
#' order statistics (`type = 1`), as `bayesnec` summarises a censored
#' posterior, so a quantile among censored draws stays infinite.
#'
#' @return A named numeric vector: `q50`, `q025`, `q975`, `p_cens`.
#' @noRd
part2_qsummary <- function(draws) {
  v <- as.numeric(draws)
  cens <- !is.finite(v) & !is.na(v)
  q <- stats::quantile(v, c(0.5, 0.025, 0.975), na.rm = TRUE, names = FALSE,
                       type = if (any(cens)) 1 else 7)
  c(q50 = q[1], q025 = q[2], q975 = q[3], p_cens = mean(cens))
}

#' Estimates of each equation
#'
#' `ne` is the no-effect draw `nec()` mixes for a model set: the `nec`
#' parameter of a threshold equation, or the NSEC of a smooth one, as
#' `bnec()` computes it. `nsec`, `ec10` and `ec50` use the package defaults
#' (`type = "absolute"`, `resolution = 500`, `sig_val = 0.01`).
#'
#' @param fit A `bayesnecfit` or `bayesmanecfit`.
#' @return A data frame, one row per equation and estimate.
#' @noRd
part2_estimates <- function(fit) {
  is_set <- inherits(fit, "bayesmanecfit")
  models <- if (is_set) fit$success_models else fit$model
  rows <- lapply(models, function(m) {
    eq <- if (is_set) bayesnec:::pull_equation(fit, m) else fit
    # A stored set keeps no per-equation ne_posterior; pull_equation() rebuilds
    # it with the resolution and sig_val the set was fitted with.
    ne <- eq$ne_posterior
    quiet <- function(expr) suppressWarnings(suppressMessages(expr))
    draws <- list(
      ne = bayesnec:::censored_infinite(ne),
      nsec = quiet(bayesnec::nsec(eq, posterior = TRUE)),
      ec10 = quiet(bayesnec::ecx(eq, ecx_val = 10, posterior = TRUE)),
      ec50 = quiet(bayesnec::ecx(eq, ecx_val = 50, posterior = TRUE))
    )
    est <- do.call(rbind, lapply(draws, part2_qsummary))
    data.frame(model = m, estimate = rownames(est), est, row.names = NULL,
               stringsAsFactors = FALSE)
  })
  do.call(rbind, rows)
}

#' Location of the divergent draws of a threshold equation
#'
#' For `nec3param` and `nec4param`: the correlation of `nec` and `beta`, the
#' mean percentile of the divergent draws within each marginal posterior, and
#' the share of `nec` draws between the two tested concentrations that bracket
#' the posterior median of `nec`.
#'
#' @param brmsfit The equation's `brmsfit`.
#' @param levels Tested concentrations.
#' @return A one-row data frame.
#' @noRd
part2_necbeta <- function(brmsfit, levels) {
  dr <- posterior::as_draws_df(brmsfit)
  np <- brms::nuts_params(brmsfit)
  div <- np[np$Parameter == "divergent__", ]
  is_div <- div$Value[match(paste(dr$.chain, dr$.iteration),
                            paste(div$Chain, div$Iteration))] == 1
  nec <- dr$b_nec_Intercept
  beta <- dr$b_beta_Intercept
  pct <- function(v) {
    if (!any(is_div, na.rm = TRUE)) return(NA_real_)
    mean(rank(v)[which(is_div)] / length(v))
  }
  med <- stats::median(nec)
  lv <- sort(unique(levels))
  lower <- max(lv[lv <= med])
  upper <- if (any(lv > med)) min(lv[lv > med]) else NA_real_
  data.frame(
    n_div_matched = sum(is_div, na.rm = TRUE),
    cor_nec_beta = stats::cor(nec, beta),
    pct_div_nec = pct(nec),
    pct_div_beta = pct(beta),
    bracket_lower = lower,
    bracket_upper = upper,
    share_nec_bracket = mean(nec >= lower & nec <= upper)
  )
}

#' `part2_necbeta()` for each threshold equation of a fit
#' @noRd
part2_necbeta_all <- function(fit, levels) {
  fits <- part2_brmsfits(fit)
  ms <- intersect(c("nec3param", "nec4param"), names(fits))
  if (!length(ms)) return(NULL)
  do.call(rbind, lapply(ms, function(m) {
    cbind(model = m, part2_necbeta(fits[[m]], levels), stringsAsFactors = FALSE)
  }))
}

#' MD5 of each equation's Stan program
#' @noRd
part2_stancode_md5 <- function(fit) {
  vapply(part2_brmsfits(fit), function(f) {
    tmp <- tempfile(fileext = ".stan")
    on.exit(unlink(tmp))
    writeLines(brms::stancode(f), tmp)
    unname(tools::md5sum(tmp))
  }, character(1))
}

#' Summary of one fitted stage of one replicate
#'
#' @param fit The fit.
#' @param stage `"primary"` or `"refit"` (the stage of every equation in it).
#' @param levels Tested concentrations.
#' @return A list of data frames: `eq` (diagnostics and stage per equation),
#'   `est` (estimates), `necbeta`, and the Stan program hashes.
#' @noRd
part2_summarise_fit <- function(fit, levels, stage = NULL) {
  diag <- part2_diagnostics(fit)
  if (!is.null(stage)) diag$stage <- stage[match(diag$model, names(stage))]
  list(eq = diag, est = part2_estimates(fit),
       necbeta = part2_necbeta_all(fit, levels),
       stancode_md5 = part2_stancode_md5(fit))
}
