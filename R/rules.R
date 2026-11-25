#' The divergence rules compared
#'
#' @return A data frame with one row per rule: `rule`, the identifier used in
#'   every output, and `div_max`, the largest share of retained draws that may
#'   be divergent for an equation to pass.
#' @noRd
divergence_rules <- function() {
  data.frame(
    rule = c("none", "p0250", "p0125", "p0100", "zero"),
    div_max = c(Inf, 0.0025, 0.00125, 0.001, 0),
    stringsAsFactors = FALSE
  )
}

#' The brmsfit of each equation of a fit
#'
#' @param x A `bayesmanecfit` or a `bayesnecfit`.
#' @return A named list of `brmsfit` objects, one per equation.
#' @noRd
equation_fits <- function(x) {
  if (inherits(x, "bayesmanecfit")) {
    out <- lapply(x$success_models, function(m) x$mod_fits[[m]]$fit)
    names(out) <- x$success_models
  } else if (inherits(x, "bayesnecfit")) {
    out <- list(x$fit)
    names(out) <- x$model
  } else {
    stop("x must be a bayesmanecfit or a bayesnecfit.", call. = FALSE)
  }
  out
}

#' Sampling diagnostics of each equation of a fit
#'
#' Reads Rhat, ESS and the divergence count through
#' `bayesnec::check_sampling()`, so that Rhat and ESS are reduced over the
#' same parameters as in the package.
#'
#' @param x A `bayesmanecfit` or a `bayesnecfit`.
#' @return A data frame with `model`, `n_div`, `ndraws`, `div_ratio`,
#'   `max_rhat` and `min_ess`, one row per equation.
#' @noRd
sampling_table <- function(x) {
  # Inf switches the divergence criterion off at bd160b83 (a count) and at the
  # production commit (a proportion, which refuses 1 or more); the rules below
  # apply their own criterion.
  cs <- suppressMessages(
    bayesnec::check_sampling(x, divergence_cutoff = Inf)
  )
  fits <- equation_fits(x)
  ndraws <- vapply(cs$model, function(m) brms::ndraws(fits[[m]]), numeric(1))
  data.frame(
    model = cs$model,
    n_div = cs$n_divergent,
    ndraws = unname(ndraws),
    div_ratio = cs$n_divergent / unname(ndraws),
    max_rhat = cs$max_rhat,
    min_ess = cs$min_ess,
    stringsAsFactors = FALSE
  )
}

#' Whether each equation passes a rule
#'
#' An equation fails when its Rhat exceeds `rhat_cutoff`, its ESS is below
#' `ess_cutoff`, or its share of divergent draws exceeds `div_max`. A missing
#' diagnostic passes, as in `bayesnec::check_sampling()`.
#'
#' @param tab A table from `sampling_table()`.
#' @param div_max A number, the `div_max` of one rule.
#' @param rhat_cutoff,ess_cutoff Numbers, the package defaults.
#' @return A logical vector, one element per row of `tab`.
#' @noRd
passes_rule <- function(tab, div_max, rhat_cutoff = 1.01, ess_cutoff = 400) {
  fail <- (!is.na(tab$max_rhat) & tab$max_rhat > rhat_cutoff) |
    (!is.na(tab$min_ess) & tab$min_ess < ess_cutoff) |
    (!is.na(tab$div_ratio) & tab$div_ratio > div_max)
  !fail
}

#' The equations passing each rule
#'
#' @param tab A table from `sampling_table()`.
#' @param rules A table from `divergence_rules()`.
#' @return A named list, one element per rule, each a list of `pass` and
#'   `fail`, the character vectors of equations passing and failing.
#' @noRd
apply_rules <- function(tab, rules = divergence_rules()) {
  out <- lapply(rules$div_max, function(d) {
    ok <- passes_rule(tab, d)
    list(pass = tab$model[ok], fail = tab$model[!ok])
  })
  names(out) <- rules$rule
  out
}
