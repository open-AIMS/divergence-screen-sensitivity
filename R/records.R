# Refits of the 51 records at the production commit under both prior sets
# (plan section 11). Each record's stored primary fit holds the reanalysis's
# fit request in its attribute "fit_request"; the refit keeps the request and
# changes only `prior_type` and the seed. Tables are returned with
# concentrations divided by the record's scale, which comes from the key and is
# never returned.

#' The prior sets, and the tag of each in file names
#' @noRd
records_prior_types <- function() c(uninformative = "uninf", regularizing = "reg")

#' Pipeline index of a record under a prior set
#'
#' 600 plus the record number under the default set, 660 plus it under the
#' regularising set.
#' @noRd
records_index <- function(id, prior_type) {
  if (!grepl("^R[0-9]{2}$", id)) stop("not a record ID: ", id, call. = FALSE)
  num <- as.integer(sub("^R", "", id))
  if (num < 1L || num > 51L) stop("no record ", id, call. = FALSE)
  base <- c(uninformative = 600L, regularizing = 660L)[prior_type]
  if (anyNA(base)) stop("unknown prior set ", prior_type, call. = FALSE)
  unname(base) + num
}

#' Every record under both prior sets, in task order
#' @noRd
records_scenarios <- function() {
  g <- expand.grid(prior_type = names(records_prior_types()),
                   anon_id = sprintf("R%02d", 1:51), stringsAsFactors = FALSE)
  g <- g[, c("anon_id", "prior_type")]
  g$index <- mapply(records_index, g$anon_id, g$prior_type, USE.NAMES = FALSE)
  g$seed <- records_seed(g$anon_id, g$prior_type)
  g
}

#' Fit seed of a record: its index as the seed of dataset 1 of a scenario
#' @noRd
records_seed <- function(id, prior_type) {
  mapply(records_index, id, prior_type, USE.NAMES = FALSE) * 1000 + 1
}

#' Seeds of a record's reweighted averages, one per rule
#' @noRd
records_avg_seeds <- function(id, prior_type, route_i, rules = part3_rules()) {
  part3_avg_seeds(list(index = records_index(id, prior_type)), 1, route_i, rules)
}

#' The family of a fit request
#'
#' The reanalysis records the family as "<family> <link>", with the family
#' named as its constructor names it ("Gamma", not "gamma").
#' @noRd
records_family <- function(desc) {
  if (inherits(desc, "family")) return(desc)
  p <- strsplit(desc, " ", fixed = TRUE)[[1]]
  if (length(p) != 2L) stop("cannot read the family ", desc, call. = FALSE)
  switch(p[1],
    gaussian = stats::gaussian(link = p[2]),
    Gamma = stats::Gamma(link = p[2]),
    binomial = stats::binomial(link = p[2]),
    negbinomial = brms::negbinomial(link = p[2]),
    beta_binomial = brms::beta_binomial(link = p[2]),
    stop("unknown family ", desc, call. = FALSE)
  )
}

#' The fit request of a stored record fit
#'
#' Stops where the request sets anything the refit would not pass on.
#'
#' @param x The stored primary `bayesmanecfit`.
#' @return A list of `formula`, `family`, `data`, `prior` (the entries the
#'   reanalysis supplied, or `NULL`), `asymptote_observed` and
#'   `stored_prior_type`.
#' @noRd
records_request <- function(x) {
  req <- attr(x, "fit_request")
  if (is.null(req)) stop("the stored fit records no fit request", call. = FALSE)
  known <- c("formula", "family", "data", "seed", "prior_type",
             "asymptote_observed", "prior", "control", "iter", "warmup", "chains")
  extra <- setdiff(names(req), known)
  if (length(extra)) {
    stop("the fit request also sets ", toString(extra), call. = FALSE)
  }
  set <- c("control", "iter", "warmup", "chains")
  set <- set[!vapply(req[set], is.null, logical(1))]
  if (length(set)) stop("the fit request sets ", toString(set), call. = FALSE)
  list(formula = stats::as.formula(req$formula), family = records_family(req$family),
       data = req$data, prior = req$prior,
       asymptote_observed = if (is.null(req$asymptote_observed)) TRUE else
         req$asymptote_observed,
       stored_prior_type = req$prior_type)
}

#' Fit a record's request under a prior set
#' @noRd
records_bnec <- function(req, prior_type, seed, cores = 4) {
  # bnec() draws initial values and the draw-index seed from the global RNG.
  set.seed(seed)
  bayesnec::bnec(req$formula, data = req$data, family = req$family,
                 prior = req$prior, prior_type = prior_type,
                 asymptote_observed = req$asymptote_observed, seed = seed,
                 backend = "cmdstanr", cores = cores, refresh = 0, silent = 2)
}

#' Prior entries of each equation against those the set and the request give
#'
#' The expected entries are `get_priors()` for the request under `prior_type`,
#' with the request's own entries in place of the set's.
#'
#' @return One row per equation: `n_entries`, `n_supplied`, `supplied_kept`
#'   and `n_other_differ`, the entries neither supplied nor equal to the set's.
#' @noRd
records_prior_check <- function(set, req, prior_type) {
  key_cols <- c("class", "coef", "group", "resp", "dpar", "nlpar")
  key <- function(p) do.call(paste, c(as.data.frame(p)[key_cols], sep = "|"))
  got <- bayesnec::get_priors(set)
  if (!is.list(got) || inherits(got, "brmsprior")) {
    got <- stats::setNames(list(got), equation_names(set))
  }
  want <- suppressMessages(bayesnec::get_priors(
    req$formula, data = req$data, family = req$family, prior_type = prior_type,
    asymptote_observed = req$asymptote_observed
  ))
  sup <- req$prior
  do.call(rbind, lapply(names(got), function(m) {
    g <- as.data.frame(got[[m]])
    w <- as.data.frame(want[[m]])
    s <- if (is.null(sup)) w[0, ] else as.data.frame(sup)[key(sup) %in% key(g), ]
    is_sup <- key(g) %in% key(s)
    expect <- w$prior[match(key(g), key(w))]
    data.frame(
      model = m, n_entries = nrow(g), n_supplied = sum(is_sup),
      supplied_kept = all(g$prior[is_sup] == s$prior[match(key(g)[is_sup], key(s))]),
      n_other_differ = sum(!is_sup & (is.na(expect) | g$prior != expect)),
      stringsAsFactors = FALSE
    )
  }))
}

#' Prior entries of each equation that differ from the stored fit's
#'
#' Compares the prior strings of each entry; no prior value is returned.
#'
#' @return One row per equation in both fits: `n_differ`, and `differ`, the
#'   entries differing or present in only one fit, as "class/nlpar/dpar"
#'   separated by ";".
#' @noRd
records_prior_vs_stored <- function(set, stored) {
  tidy <- function(f) {
    p <- as.data.frame(f$prior)
    p <- p[nzchar(p$prior), ]
    data.frame(key = paste(p$class, p$coef, p$group, p$resp, p$dpar, p$nlpar, sep = "|"),
               label = paste(p$class, p$nlpar, p$dpar, sep = "/"), prior = p$prior,
               stringsAsFactors = FALSE)
  }
  new <- equation_fits(set)
  old <- equation_fits(stored)
  do.call(rbind, lapply(intersect(names(new), names(old)), function(m) {
    d <- merge(tidy(new[[m]]), tidy(old[[m]]), by = c("key", "label"), all = TRUE)
    bad <- is.na(d$prior.x) | is.na(d$prior.y) | d$prior.x != d$prior.y
    data.frame(model = m, n_differ = sum(bad), differ = paste(d$label[bad], collapse = ";"),
               stringsAsFactors = FALSE)
  }))
}

#' Equation names of a fit
#' @noRd
equation_names <- function(x) {
  if (inherits(x, "bayesmanecfit")) names(x$mod_fits) else x$model
}

#' Columns of a table that hold concentrations
#' @noRd
records_conc_columns <- function(df) {
  grep("^(ne|nsec|ec10|ec50|ec50r)_q(50|025|975)$", names(df), value = TRUE)
}

#' Divide the concentration columns of a table by the record's scale
#' @noRd
records_normalise <- function(df, conc_scale) {
  for (col in records_conc_columns(df)) df[[col]] <- df[[col]] / conc_scale
  df
}

#' Per-equation table and rule averages of one record's fitted set
#'
#' As `part2_average_fit()`, on the record's own concentration scale, with the
#' concentration columns then divided by `conc_scale`.
#'
#' @param conc_scale The key's scale; the fit's reporting scale must equal it.
#' @return A list of `eq`, `avg`, `x_fit` and `n_notes`. The notes quote
#'   concentrations on the record's own scale, so only their number is kept.
#' @noRd
records_average_fit <- function(x, seeds, conc_scale, cores = 1,
                                rules = part3_rules()) {
  scale <- reporting_scale(x)
  if (!isTRUE(all.equal(scale$conc_scale, conc_scale))) {
    stop("the fit's reporting scale differs from the key's", call. = FALSE)
  }
  tab <- sampling_table(x)
  est <- part2_all_estimates(x, scale$xform, cores)[tab$model]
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
  avg <- part2_rule_averages(x, est, tab, seeds, rules)
  list(eq = records_normalise(eq, conc_scale), avg = records_normalise(avg, conc_scale),
       x_fit = scale$x_fit,
       n_notes = length(unique(unlist(lapply(est, `[[`, "notes")))))
}

#' Paths of one record's refit under one prior set
#' @noRd
records_paths <- function(root, id, prior_type) {
  tag <- records_prior_types()[[prior_type]]
  list(fit_primary = file.path(root, "fits", id, paste0(tag, "_primary.rds")),
       fit_refit = file.path(root, "fits", id, paste0(tag, "_refit.rds")),
       out = file.path(root, "out", paste0(id, "_", tag, ".rds")))
}

#' Fit, refit and average one record under one prior set
#'
#' Fits the record's request at the set's priors, refits each equation failing
#' 0.125% as the simulations do, and averages both routes under every rule.
#' The fits stay under `root`; the output holds no data, prior values, notes
#' or concentrations on the record's own scale.
#'
#' @param path The stored primary fit, already checked against the key.
#' @param conc_scale The record's scale, from the key.
#' @noRd
records_run <- function(id, prior_type, path, root, conc_scale, cores = 4,
                        rules = part3_rules()) {
  p <- records_paths(root, id, prior_type)
  if (file.exists(p$out)) return(invisible("skipped"))
  stored <- readRDS(path)
  req <- records_request(stored)
  seed <- records_seed(id, prior_type)
  fit1 <- part2_timed(function() records_bnec(req, prior_type, seed, cores))
  part2_save(fit1$value, p$fit_primary)
  diag1 <- part2_diagnostics(fit1$value)
  failed <- diag1$model[part2_fails_p0125(diag1)]
  ref <- part2_timed(function() part2_refit_set(fit1$value, failed, seed, cores))
  if (length(ref$value$refitted)) part2_save(ref$value$set, p$fit_refit)

  t0 <- proc.time()[["elapsed"]]
  routes <- list(primary = records_average_fit(
    fit1$value, records_avg_seeds(id, prior_type, 1, rules), conc_scale, cores, rules
  ))
  routes$primary$eq$stage <- "primary"
  if (length(ref$value$refitted)) {
    routes$refit <- records_average_fit(
      ref$value$set, records_avg_seeds(id, prior_type, 2, rules), conc_scale, cores,
      rules
    )
    routes$refit$eq$stage <- ifelse(routes$refit$eq$model %in% ref$value$refitted,
                                    "refit", "primary")
  } else {
    routes$refit <- routes$primary
  }
  bind <- function(part) {
    dplyr::bind_rows(lapply(names(routes), function(r) {
      cbind(anon_id = id, prior_type = prior_type, route = r, routes[[r]][[part]],
            stringsAsFactors = FALSE)
    }))
  }

  f_new <- equation_fits(fit1$value)[[1]]
  f_old <- equation_fits(stored)[[1]]
  cols <- names(f_old$data)
  rec <- bayesnec::bnec_record(fit1$value)
  out <- list(
    anon_id = id, prior_type = prior_type, index = records_index(id, prior_type),
    seed = seed, stored_prior_type = req$stored_prior_type,
    supplied = if (is.null(req$prior)) character() else
      paste(req$prior$class, req$prior$nlpar, sep = "_"),
    asymptote_observed = req$asymptote_observed,
    x_fit = routes$primary$x_fit,
    data_match = all(cols %in% names(f_new$data)) &&
      isTRUE(all.equal(f_new$data[cols], f_old$data[cols], check.attributes = FALSE)),
    family_match = identical(f_new$family$family, f_old$family$family) &&
      identical(f_new$family$link, f_old$family$link),
    models = list(
      stored = c(stored$success_models, names(stored$failed_models)),
      stored_failed = names(stored$failed_models),
      requested = rec$requested, attempted = rec$attempted,
      excluded = rec$excluded$model,
      failed = names(bayesnec::failed_models(fit1$value))
    ),
    n_substitutions = if (is.null(rec$substitutions)) 0L else nrow(rec$substitutions),
    prior_check = records_prior_check(fit1$value, req, prior_type),
    prior_vs_stored = records_prior_vs_stored(fit1$value, stored),
    diag_primary = diag1, refitted = ref$value$refitted,
    refit_errors = names(ref$value$errors),
    eq = bind("eq"), avg = bind("avg"),
    n_notes = max(routes$primary$n_notes, routes$refit$n_notes),
    timing = data.frame(fit_s = fit1$elapsed_s, refit_s = ref$elapsed_s,
                        average_s = proc.time()[["elapsed"]] - t0,
                        new_programs = fit1$new_programs + ref$new_programs),
    session = part2_session()
  )
  part2_save(out, p$out)
  invisible("done")
}
