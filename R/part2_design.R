# Design and truths of Part 2, read from the motivating record's primary fit.

#' Build the anonymised design of Part 2
#'
#' Reads `R15`'s primary fit, checks the family, link and an untransformed
#' predictor, and returns the normalised design, the fit request to reproduce
#' and the posterior medians of `nec4param` and `ecxll4`. Concentrations, `nec`,
#' `ec50` and `beta` are put on the normalised scale; the scale factor itself
#' is not returned, so it never reaches `data/`.
#'
#' @param fit_path Path to the record's `primary.rds`.
#' @param anon_id The record's anonymised ID.
#' @return A list.
#' @noRd
part2_build_design <- function(fit_path, anon_id = "R15") {
  x <- readRDS(fit_path)
  stopifnot(inherits(x, "bayesmanecfit"))
  req <- attr(x, "fit_request")
  for (m in c("nec4param", "ecxll4")) {
    fam <- x$mod_fits[[m]]$fit$family
    if (!identical(fam$family, "gaussian") || !identical(fam$link, "identity")) {
      stop(m, " is not gaussian with an identity link", call. = FALSE)
    }
  }
  # Normalising assumes the predictor enters the curve untransformed.
  eq <- x$mod_fits$nec4param
  x_term <- eq$bayesnecformula[[3]][[2]]
  if (!is.name(x_term)) {
    stop("the predictor is transformed inside crf()", call. = FALSE)
  }
  conc <- eq$fit$data[[as.character(x_term)]]
  scale <- max(conc)
  reps <- table(conc)
  if (length(unique(reps)) != 1L) stop("unequal replication", call. = FALSE)
  medians <- function(m, pars) {
    dr <- as.data.frame(brms::as_draws_df(x$mod_fits[[m]]$fit))
    out <- vapply(pars, function(p) {
      col <- if (p == "sigma") "sigma" else paste0("b_", p, "_Intercept")
      stats::median(dr[[col]])
    }, numeric(1))
    out[["beta"]] <- out[["beta"]] + log(scale)
    for (p in intersect(c("nec", "ec50"), pars)) out[[p]] <- out[[p]] / scale
    out
  }
  list(
    anon_id = anon_id,
    levels = sort(unique(conc)) / scale,
    n_rep = as.integer(reps[[1]]),
    family = "gaussian",
    link = "identity",
    response = "continuous, one value per replicate, near 1 at the control",
    fit_request = list(
      model = "decline",
      models = x$success_models,
      prior_type = req$prior_type,
      asymptote_observed = req$asymptote_observed,
      sampler = "bnec() defaults: 4 chains, iter 10000, warmup 8000, thin 1, adapt_delta 0.8, max_treedepth 10"
    ),
    truth = list(
      nec4param = medians("nec4param", c("top", "bot", "beta", "nec", "sigma")),
      ecxll4 = medians("ecxll4", c("top", "bot", "beta", "ec50", "sigma"))
    ),
    note = paste("Posterior medians of the record's primary fit; nec, ec50 and",
                 "beta on the normalised concentration scale.")
  )
}
