# Designs of the 51 reanalysis records, read from their primary fits, so that
# Part 3 can choose representative designs. Concentrations are divided by each
# record's highest tested concentration on the reporting scale, and no value on
# the recorded scale is returned.

#' Design summary of one record
#'
#' @param id The anonymised record ID.
#' @param path Path to the record's primary fit.
#' @return A one-row data frame.
#' @noRd
part3_design_row <- function(id, path) {
  x <- readRDS(path)
  scale <- reporting_scale(x)
  fits <- equation_fits(x)
  first <- if (inherits(x, "bayesmanecfit")) x$mod_fits[[1]] else x
  f1 <- first$fit
  bdat <- stats::model.frame(first$bayesnecformula, data = f1$data)
  xv <- bayesnec:::retrieve_var(bdat, "x_var")
  yv <- bayesnec:::retrieve_var(bdat, "y_var")
  tr <- bayesnec:::retrieve_var(bdat, "trials_var")
  conc <- if (is.null(scale$xform)) xv else scale$xform(xv)
  conc <- conc / scale$conc_scale
  y <- if (is.null(tr)) yv else yv / tr
  lv <- sort(unique(signif(conc, 10)))
  reps <- as.vector(table(signif(conc, 10)))
  nz <- lv[lv > 0]
  ratios <- if (length(nz) > 1) nz[-1] / nz[-length(nz)] else NA_real_
  mean_at <- function(v) mean(y[signif(conc, 10) == v])
  req <- attr(x, "fit_request")
  wi <- if (inherits(x, "bayesmanecfit")) {
    stats::setNames(x$mod_stats$wi, x$mod_stats$model)
  } else {
    stats::setNames(1, x$model)
  }
  best <- names(wi)[which.max(wi)]
  bf <- fits[[best]]
  dr <- as.data.frame(posterior::as_draws_df(bf))
  inv <- stats::make.link(bf$family$link)$linkinv
  plateau_model <- if (all(c("b_bot_Intercept", "b_top_Intercept") %in% names(dr))) {
    inv(stats::median(dr$b_bot_Intercept)) / inv(stats::median(dr$b_top_Intercept))
  } else {
    NA_real_
  }
  tab <- sampling_table(x)
  pass <- passes_rule(tab, 0.00125)
  data.frame(
    anon_id = id,
    family = f1$family$family,
    link = f1$family$link,
    x_fit = scale$x_fit,
    n_obs = length(y),
    trials_median = if (is.null(tr)) NA_real_ else stats::median(tr),
    n_conc = length(lv),
    control_zero = min(lv) == 0,
    min_rep = min(reps),
    median_rep = stats::median(reps),
    max_rep = max(reps),
    c1 = if (length(nz)) min(nz) else NA_real_,
    ratio_median = stats::median(ratios),
    ratio_min = min(ratios),
    ratio_max = max(ratios),
    log_ratio_cv = stats::sd(log(ratios)) / mean(log(ratios)),
    plateau_observed = mean_at(max(lv)) / mean_at(min(lv)),
    plateau_model = plateau_model,
    best_model = best,
    best_weight = max(wi),
    n_eq = length(fits),
    # A set named in the formula; any other formula is not reproduced here.
    model_set = if (!is.null(req$formula) &&
                      grepl('model = "[a-z_]+"', req$formula)) {
      sub('.*model = "([a-z_]+)".*', "\\1", req$formula)
    } else {
      "other"
    },
    prior_type = if (is.null(req$prior_type)) NA_character_ else req$prior_type,
    weight_failing_p0125 = sum(wi[tab$model[!pass]]),
    n_failing_p0125 = sum(!pass),
    stringsAsFactors = FALSE
  )
}

#' Levels of one record, normalised, for the spacing figure
#' @noRd
part3_design_levels <- function(id, path) {
  x <- readRDS(path)
  scale <- reporting_scale(x)
  first <- if (inherits(x, "bayesmanecfit")) x$mod_fits[[1]] else x
  bdat <- stats::model.frame(first$bayesnecformula, data = first$fit$data)
  xv <- bayesnec:::retrieve_var(bdat, "x_var")
  conc <- if (is.null(scale$xform)) xv else scale$xform(xv)
  conc <- signif(conc / scale$conc_scale, 10)
  tab <- table(conc)
  data.frame(anon_id = id, level = as.numeric(names(tab)), n = as.vector(tab))
}

#' Residual shape of a record's highest-weight equation
#'
#' The posterior median of the `shape` parameter of a Gamma fit, and the
#' residual coefficient of variation it implies, 1 / sqrt(shape).
#' @noRd
part3_record_shape <- function(id, path) {
  x <- readRDS(path)
  wi <- stats::setNames(x$mod_stats$wi, x$mod_stats$model)
  best <- names(wi)[which.max(wi)]
  dr <- as.data.frame(posterior::as_draws_df(equation_fits(x)[[best]]))
  shape <- stats::median(dr$shape)
  data.frame(anon_id = id, best_model = best, shape = shape,
             cv = 1 / sqrt(shape), stringsAsFactors = FALSE)
}
