# Fitting and refitting of Part 2.
#
# Fits reproduce the motivating record's own fit request: a gaussian response
# with the identity link, prior_type = "regularizing" and the sampler defaults
# of bnec(). Priors are fixed per scenario so that every replicate compiles to
# the same Stan program.

#' Settings of a refit, as in the reanalysis
#' @noRd
part2_refit_args <- list(
  control = list(adapt_delta = 0.99, max_treedepth = 12),
  iter = 16000, warmup = 8000, thin = 4
)

#' Model formula for one equation or a named set
#'
#' @param model `"nec4param"`, `"decline"`, or a vector of equation names.
#' @noRd
part2_formula <- function(model) {
  stats::as.formula(paste0("response ~ crf(conc, model = ",
                           paste(deparse(model), collapse = ""), ")"))
}

#' Equations an arm fits
#' @noRd
part2_arm_model <- function(spec) {
  if (identical(spec$arm, "A")) "nec4param" else "decline"
}

#' Fixed priors of a scenario
#'
#' `get_priors()` on replicate 0 runs the sequence `bnec()` runs before
#' fitting, so it returns the default priors of that dataset without
#' sampling.
#'
#' @return A `brmsprior` for one equation, or a named list of them.
#' @noRd
part2_priors <- function(spec, design, model = part2_arm_model(spec)) {
  d0 <- part2_simulate(spec, design, 0)
  bayesnec::get_priors(part2_formula(model), data = d0,
                       family = stats::gaussian(),
                       prior_type = design$fit_request$prior_type)
}

#' Fit one replicate with bnec()
#'
#' @param data Simulated data.
#' @param model Equation or set name.
#' @param prior Fixed priors from `part2_priors()`.
#' @param seed Replicate seed.
#' @param ... Further arguments to `bnec()`, which passes them to `brm()`.
#' @noRd
part2_bnec <- function(data, model, prior, seed, design, cores = 4, ...) {
  # bnec() draws the model-average draw index from the global RNG.
  set.seed(seed)
  bayesnec::bnec(part2_formula(model), data = data,
                 family = stats::gaussian(), prior = prior,
                 prior_type = design$fit_request$prior_type,
                 seed = seed, backend = "cmdstanr", cores = cores,
                 refresh = 0, silent = 2, ...)
}

#' Refit one equation with the refit settings
#'
#' Calls `update()` on the single-equation fit, keeping its priors and data,
#' as the reanalysis did.
#'
#' @param fit A `bayesnecfit`.
#' @noRd
part2_refit <- function(fit, seed, cores = 4) {
  set.seed(seed)
  do.call(stats::update, c(list(fit, seed = seed, cores = cores,
                                refresh = 0, silent = 2), part2_refit_args))
}

#' Equations that fail the 0.125% rule
#'
#' Decides only which equations are refitted. The five rules themselves are
#' applied later by `R/rules.R`.
#'
#' @param diag A table from `part2_diagnostics()`.
#' @return A logical vector.
#' @noRd
part2_fails_p0125 <- function(diag) {
  fail <- diag$max_rhat > 1.01 | diag$min_ess < 400 |
    diag$n_div / diag$ndraws > 0.00125
  fail | is.na(fail)
}

#' Refit the failing equations of a set and reassemble it
#'
#' Follows the reanalysis: each failing equation is pulled out and refitted
#' alone, the rest are kept with `amend()`, and the parts are joined with
#' `c()`, which recomputes the weights.
#'
#' @param fit A `bayesmanecfit`.
#' @param failed Names of the equations to refit.
#' @return A list: `set`, `refitted`, `errors`.
#' @noRd
part2_refit_set <- function(fit, failed, seed, cores = 4) {
  refits <- list()
  errors <- character()
  for (m in failed) {
    r <- tryCatch(part2_refit(bayesnec::pull_out(fit, model = m), seed, cores),
                  error = function(e) e)
    if (inherits(r, "error")) errors[[m]] <- conditionMessage(r) else refits[[m]] <- r
  }
  if (!length(refits)) {
    return(list(set = fit, refitted = character(), errors = errors))
  }
  keep <- setdiff(fit$success_models, names(refits))
  # amend() and c() draw new draw-index seeds from the global RNG.
  set.seed(seed)
  parts <- c(if (length(keep)) list(bayesnec::amend(fit, drop = names(refits))),
             unname(refits))
  set <- if (length(parts) == 1L) parts[[1]] else do.call(c, parts)
  list(set = set, refitted = names(refits), errors = errors)
}

#' Names of the compiled programs in a cmdstanr cache directory
#' @noRd
part2_programs <- function(cache) {
  f <- list.files(cache, pattern = "^model_[0-9a-f]+$", full.names = TRUE)
  stats::setNames(as.numeric(file.mtime(f)), basename(f))
}

#' Number of programs compiled or rewritten between two cache listings
#' @noRd
part2_new_programs <- function(before, after) {
  sum(!names(after) %in% names(before)) +
    sum(after[names(after) %in% names(before)] !=
          before[names(after)[names(after) %in% names(before)]])
}
