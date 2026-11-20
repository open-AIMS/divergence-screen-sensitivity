#' The stages a record can have, in the order they were fitted
#' @noRd
part1_stages <- function() c("primary", "refit", "refit2")

#' Sampler settings and an identity check for each equation of a stage
#'
#' @param x A `bayesmanecfit`.
#' @return A data frame with `model`, `iter`, `warmup`, `thin`,
#'   `adapt_delta` and `fingerprint`. Two stages hold the same fit of an
#'   equation where the fingerprints are equal.
#' @noRd
stage_settings <- function(x) {
  res <- bayesnec:::recorded_expand_args(list(x))$resolution
  rows <- lapply(x$success_models, function(m) {
    fit <- x$mod_fits[[m]]$fit
    sa <- fit$fit@stan_args[[1]]
    ad <- sa$control$adapt_delta
    lp <- sum(as.numeric(brms::as_draws_matrix(fit, variable = "lp__")))
    data.frame(
      model = m, iter = sa$iter, warmup = sa$warmup, thin = sa$thin,
      adapt_delta = if (is.null(ad)) NA_real_ else ad,
      fingerprint = paste(sa$iter, sa$warmup, sa$thin, ad, sa$seed,
                          sprintf("%.12g", lp), res, sep = "|"),
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}

#' Where the `nec` draws of a threshold equation lie against `beta`
#'
#' @param fit The `brmsfit` of `nec3param` or `nec4param`.
#' @param x_tested The tested concentrations on the fitted scale.
#' @return A one-row data frame: `cor_nec_beta` over all draws;
#'   `pct_nec_div` and `pct_beta_div`, the mean percentile of the divergent
#'   draws within each marginal posterior; `lo_level` and `hi_level`, the
#'   ranks (0 for the lowest) of the tested concentrations bracketing the
#'   median `nec`; and `share_bracket`, the share of `nec` draws between them.
#' @noRd
nec_beta_location <- function(fit, x_tested) {
  d <- brms::as_draws_df(fit, variable = c("b_nec_Intercept",
                                           "b_beta_Intercept"))
  np <- brms::nuts_params(fit, pars = "divergent__")
  key_d <- paste(d$.chain, d$.iteration)
  key_np <- paste(np$Chain, np$Iteration)
  div <- np$Value[match(key_d, key_np)] == 1
  if (anyNA(div)) {
    stop("Divergence flags do not align with the draws.", call. = FALSE)
  }
  nec <- d$b_nec_Intercept
  beta <- d$b_beta_Intercept
  pct <- function(v) if (any(div)) mean(stats::ecdf(v)(v[div])) else NA_real_
  xs <- sort(unique(x_tested))
  med <- stats::median(nec)
  lo <- if (any(xs <= med)) max(which(xs <= med)) else NA_integer_
  hi <- if (any(xs > med)) min(which(xs > med)) else NA_integer_
  share <- if (is.na(lo) || is.na(hi)) {
    NA_real_
  } else {
    mean(nec >= xs[lo] & nec <= xs[hi])
  }
  data.frame(
    n_div_flagged = sum(div), cor_nec_beta = stats::cor(nec, beta),
    pct_nec_div = pct(nec), pct_beta_div = pct(beta),
    lo_level = lo - 1L, hi_level = hi - 1L, share_bracket = share
  )
}

#' The tested concentrations of a fit on its fitted scale
#' @noRd
fitted_x <- function(x) {
  f1 <- x$mod_fits[[1]]
  mf <- stats::model.frame(f1$bayesnecformula, data = f1$fit$data)
  bayesnec:::sub_x_transformation(
    bayesnec:::retrieve_var(mf, "x_var", error = TRUE), f1$bayesnecformula
  )
}

#' Columns of the four estimate summaries that are concentrations
#' @noRd
conc_columns <- function(df) {
  grep("^(ne|nsec|ec10|ec50)_q(50|025|975)$", names(df), value = TRUE)
}

#' Divide the concentration columns by the record's scale
#' @noRd
normalise_conc <- function(df, conc_scale) {
  for (col in conc_columns(df)) df[[col]] <- df[[col]] / conc_scale
  df
}

#' Summaries of one equation's own draws
#' @noRd
equation_summary <- function(e) {
  vals <- unlist(lapply(estimate_names(), function(what) {
    s <- summarise_draws(e$draws[[what]])
    stats::setNames(s, paste(what, names(s), sep = "_"))
  }))
  as.data.frame(as.list(vals))
}

#' Seeds for the reweighted averages of one record
#'
#' @param id The anonymised record ID, `Rxx`.
#' @param route_i 1 for `primary`, 2 for `refit`.
#' @param n Number of seeds; `offset` separates the noise seeds.
#' @noRd
part1_seeds <- function(id, route_i, n, offset = 0) {
  num <- as.integer(sub("^R", "", id))
  20261121 + offset + 1000 * num + 100 * route_i + seq_len(n)
}

#' Part 1 for one record
#'
#' Reads every stage of the record, computes each distinct equation fit's
#' estimate draws once, and returns the tables of the specification
#' ("Part 1, the existing fits"). Concentrations in the returned tables are
#' divided by `conc_scale`, which is returned separately and must not be
#' written to the repository.
#'
#' @param id The anonymised record ID.
#' @param paths A named character vector of `primary`, `refit` and `refit2`
#'   file paths, `NA` where a stage does not exist.
#' @param cores Workers for `parallel::mclapply()` over equation fits.
#' @param n_noise Number of weight seeds for the unscreened set.
#' @return A list of `eq`, `avg`, `ladder`, `necbeta`, `noise`, `meta`,
#'   `notes` (warnings raised, which quote unscaled concentrations) and
#'   `conc_scale`.
#' @noRd
part1_record <- function(id, paths, cores = 4, n_noise = 10) {
  t0 <- Sys.time()
  paths <- paths[part1_stages()]
  paths <- paths[!is.na(paths)]
  stages <- lapply(paths, readRDS)
  scale <- reporting_scale(stages$primary)
  tabs <- lapply(stages, sampling_table)
  sets <- lapply(stages, stage_settings)

  # The stage in which each equation's fit first appears. An equation not
  # refitted at a later stage keeps the fit of the stage before.
  source_stage <- list()
  for (s in names(stages)) {
    prev <- if (s == "primary") NULL else names(stages)[match(s, names(stages)) - 1]
    src <- stats::setNames(rep(s, nrow(sets[[s]])), sets[[s]]$model)
    if (!is.null(prev)) {
      same <- match(sets[[s]]$fingerprint, sets[[prev]]$fingerprint)
      keep <- !is.na(same) & sets[[prev]]$model[same] == sets[[s]]$model
      src[keep] <- source_stage[[prev]][sets[[s]]$model[keep]]
    }
    source_stage[[s]] <- src
  }
  jobs <- do.call(rbind, lapply(names(stages), function(s) {
    m <- names(source_stage[[s]])[source_stage[[s]] == s]
    if (length(m)) data.frame(stage = s, model = m, stringsAsFactors = FALSE)
  }))
  res <- parallel::mclapply(seq_len(nrow(jobs)), function(i) {
    equation_estimates(stages[[jobs$stage[i]]], jobs$model[i], scale$xform)
  }, mc.cores = cores, mc.preschedule = FALSE)
  failed <- vapply(res, function(r) inherits(r, "try-error") || is.null(r),
                   logical(1))
  if (any(failed)) {
    stop("Estimates failed for ",
         paste(jobs$stage[failed], jobs$model[failed], collapse = ", "), ": ",
         paste(unique(vapply(res[failed], as.character, "")), collapse = "; "),
         call. = FALSE)
  }
  names(res) <- paste(jobs$stage, jobs$model, sep = ":")
  est_for <- function(s) {
    m <- names(stages[[s]]$mod_fits)
    stats::setNames(res[paste(source_stage[[s]][m], m, sep = ":")], m)
  }

  route_stage <- c(
    primary = "primary",
    refit = if ("refit2" %in% names(stages)) "refit2" else "refit"
  )
  eq <- list(); avg <- list(); noise_w <- list(); noise_e <- list()
  for (route_i in seq_along(route_stage)) {
    route <- names(route_stage)[route_i]
    s <- route_stage[[route]]
    x <- stages[[s]]
    est <- est_for(s)
    tab <- tabs[[s]]
    set <- sets[[s]][match(tab$model, sets[[s]]$model), ]
    wi_full <- stored_index(x)$wi
    eq[[route]] <- cbind(
      data.frame(anon_id = id, route = route, model = tab$model,
                 fit_stage = unname(source_stage[[s]][tab$model]),
                 adapt_delta = set$adapt_delta, iter = set$iter,
                 warmup = set$warmup, thin = set$thin, stringsAsFactors = FALSE),
      tab[, c("n_div", "ndraws", "div_ratio", "max_rhat", "min_ess")],
      data.frame(wi_full = unname(wi_full[tab$model]),
                 ne_type = vapply(est[tab$model], `[[`, "", "ne_type"),
                 x_fit = scale$x_fit, stringsAsFactors = FALSE),
      dplyr::bind_rows(lapply(est[tab$model], equation_summary))
    )
    rules <- divergence_rules()
    seeds <- stats::setNames(part1_seeds(id, route_i, nrow(rules)), rules$rule)
    avg[[route]] <- cbind(
      data.frame(anon_id = id, route = route, x_fit = scale$x_fit,
                 stringsAsFactors = FALSE),
      rule_averages(x, est, tab, seeds, rules)
    )
    nz <- weight_noise(x, est, part1_seeds(id, route_i, n_noise, offset = 5e5))
    if (!is.null(nz)) {
      noise_w[[route]] <- cbind(data.frame(anon_id = id, route = route),
                                nz$weights)
      noise_e[[route]] <- cbind(data.frame(anon_id = id, route = route),
                                nz$estimates)
    }
  }
  eq <- normalise_conc(dplyr::bind_rows(eq), scale$conc_scale)
  avg <- normalise_conc(dplyr::bind_rows(avg), scale$conc_scale)
  rownames(eq) <- NULL
  noise <- list(
    weights = dplyr::bind_rows(noise_w),
    estimates = normalise_conc(dplyr::bind_rows(noise_e), scale$conc_scale)
  )

  # The ladder: every equation whose fit changed between stages, one row per
  # stage present.
  all_models <- unique(unlist(lapply(sets, `[[`, "model")))
  changed <- all_models[vapply(all_models, function(m) {
    srcs <- unlist(lapply(source_stage, function(src) src[m]))
    length(unique(stats::na.omit(srcs))) > 1
  }, logical(1))]
  ladder <- dplyr::bind_rows(lapply(changed, function(m) {
    dplyr::bind_rows(lapply(names(stages), function(s) {
      if (!m %in% sets[[s]]$model) return(NULL)
      set <- sets[[s]][sets[[s]]$model == m, ]
      tab <- tabs[[s]][tabs[[s]]$model == m, ]
      src <- source_stage[[s]][[m]]
      cbind(
        data.frame(anon_id = id, model = m, stage = s, fit_stage = src,
                   adapt_delta = set$adapt_delta, iter = set$iter,
                   warmup = set$warmup, thin = set$thin,
                   stringsAsFactors = FALSE),
        tab[, c("n_div", "ndraws", "div_ratio", "max_rhat", "min_ess")],
        equation_summary(res[[paste(src, m, sep = ":")]])
      )
    }))
  }))
  if (nrow(ladder)) {
    ladder <- normalise_conc(ladder, scale$conc_scale)
    rownames(ladder) <- NULL
  }

  # nec-beta location for each threshold equation fit with a divergence.
  x_tested <- fitted_x(stages$primary)
  necbeta <- dplyr::bind_rows(lapply(names(stages), function(s) {
    dplyr::bind_rows(lapply(intersect(c("nec3param", "nec4param"),
                                      sets[[s]]$model), function(m) {
      tab <- tabs[[s]][tabs[[s]]$model == m, ]
      if (tab$n_div == 0) return(NULL)
      fit <- stages[[s]]$mod_fits[[m]]$fit
      cbind(
        data.frame(anon_id = id, model = m, stage = s,
                   fit_stage = source_stage[[s]][[m]],
                   adapt_delta = sets[[s]]$adapt_delta[sets[[s]]$model == m],
                   n_div = tab$n_div, ndraws = tab$ndraws,
                   stringsAsFactors = FALSE),
        nec_beta_location(fit, x_tested)
      )
    }))
  }))

  # The warnings quote concentrations on the original scale, so they are
  # returned for the log and must not be saved with the tables.
  notes <- unique(unlist(lapply(res, `[[`, "notes")))
  meta <- data.frame(
    anon_id = id, x_fit = scale$x_fit,
    stages = paste(names(stages), collapse = ","),
    n_fits = nrow(jobs), seconds = as.numeric(Sys.time() - t0, units = "secs"),
    bayesnec = as.character(utils::packageVersion("bayesnec")),
    n_notes = length(notes), stringsAsFactors = FALSE
  )
  list(eq = eq, avg = avg, ladder = ladder, necbeta = necbeta, noise = noise,
       meta = meta, notes = notes, conc_scale = scale$conc_scale)
}
