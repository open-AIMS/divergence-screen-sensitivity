# Families and the full model set (families, plan section 6). Negative
# binomial and beta-binomial responses at the analogue of geo_r3_p70_log
# (geometric levels, three observations, plateau 0.70, log axis), through
# the Part 3 pipeline and the SBC of Part 4's seven equations with second
# runs; and the 24-equation `all` set at R15_r2_p70 and geo_r3_p70_log
# through the pipeline. Every cell is run under both prior sets. Builds on
# R/part3_sim.R, R/part3_run.R, R/part5_sbc.R, R/logaxis.R, R/priorset.R and
# R/sbc2.R.

#' Dispersion of one negative binomial or beta-binomial record
#'
#' Reads the posterior median of `shape` or `phi` of the record's
#' highest-weight equation, as `part3_record_shape()` reads a Gamma record.
#' The records' counts were fitted with `rate()`, under which brms gives a
#' count the shape `shape * denominator`; `dispersion` is that count-level
#' shape at the record's median denominator, and `phi` for a beta-binomial
#' record. `control_mean` is on the response scale and must not be written to
#' the repository per record.
#' @return A one-row data frame.
#' @noRd
families_record_dispersion <- function(id, path) {
  x <- readRDS(path)
  fits <- equation_fits(x)
  wi <- stats::setNames(x$mod_stats$wi, x$mod_stats$model)
  best <- names(wi)[which.max(wi)]
  bf <- fits[[best]]
  fam <- bf$family$family
  par <- switch(fam, negbinomial = "shape", beta_binomial = "phi",
                stop(id, " is neither negative binomial nor beta-binomial", call. = FALSE))
  med <- stats::median(as.data.frame(posterior::as_draws_df(bf))[[par]])
  sd <- brms::standata(bf)
  first <- x$mod_fits[[best]]
  bdat <- stats::model.frame(first$bayesnecformula, data = bf$data)
  xv <- bayesnec:::retrieve_var(bdat, "x_var")
  if (length(xv) != length(sd$Y)) stop(id, ": the data and the Stan data differ in length")
  ctl <- xv == min(xv)
  exposure <- if (is.null(sd$denom)) NA_real_ else stats::median(sd$denom)
  trials <- if (is.null(sd$trials)) NA_real_ else stats::median(sd$trials)
  data.frame(
    anon_id = id, family = fam, link = bf$family$link, best_model = best,
    best_weight = max(wi), parameter = par, posterior_median = med,
    exposure = exposure,
    dispersion = if (is.na(exposure)) med else med * exposure,
    trials_median = trials,
    control_mean = if (is.null(sd$trials)) mean(sd$Y[ctl]) else
      mean(sd$Y[ctl] / sd$trials[ctl]),
    stringsAsFactors = FALSE
  )
}

#' Dispersion and scale of the negative binomial and beta-binomial designs
#'
#' Medians over the records of each family (data/families/dispersion.csv,
#' from analysis/families_dispersion.R), to two significant figures. The
#' negative binomial `shape` is the count-level shape of
#' `families_record_dispersion()` and `top` the median control mean count. The
#' beta-binomial `top` is `part4_binomial_top`, as in the binomial designs.
#' Changing a value changes every truth, prior and dataset of its design.
#' @noRd
families_nb <- list(shape = 16, top = 740)
families_bb <- list(phi = 28, trials = 100L, top = 0.95)

#' Shape of the low-noise negative binomial cell
#'
#' Set, not read from the records: at `families_nb$top` it gives a control
#' coefficient of variation of 0.050, near that of the other families of
#' geo_r3_p70_log (`families_control_cv()`).
#' @noRd
families_nb_low <- list(shape = 900, tag = "nb900")

#' The records whose medians give `families_nb` and `families_bb`
#' @noRd
families_records <- list(negbinomial = c("R01", "R20", "R21", "R33"),
                         beta_binomial = c("R07", "R10", "R14", "R22", "R23"))

#' Short names of the families in cell names
#' @noRd
families_tag <- c(negbinomial = "nb", beta_binomial = "bb")

#' Datasets of each pipeline scenario and draws of each SBC cell
#' @noRd
families_n_datasets <- 50L
families_n_draws <- 200L

#' Hormesis equations of the `all` set, as `bayesnec::models()$hormesis` lists
#' them at the production commit
#' @noRd
families_hormesis <- c("nechorme", "nechorme4", "neclinhorme", "nechormepwr",
                       "nechorme4pwr", "nechormepwr01", "ecxhormebc4", "ecxhormebc5")

#' A geo_r3_p70_log truth under another family
#'
#' The curve is scaled to the family's control mean, which leaves every
#' absolute ECx, and so the log-axis `beta` of `logaxis_beta()`, unchanged.
#' @noRd
families_family <- function(geo, family) {
  s <- geo
  top <- if (family == "negbinomial") families_nb$top else families_bb$top
  s$bot <- s$bot * top / s$top
  s$top <- top
  s$sigma <- NA_real_
  s$family <- family
  s$shape <- if (family == "negbinomial") families_nb$shape else NA_real_
  s$phi <- if (family == "beta_binomial") families_bb$phi else NA_real_
  s$trials <- if (family == "beta_binomial") families_bb$trials else NA_integer_
  s$cell <- sub("_log$", paste0("_", families_tag[[family]], "_log"), s$cell)
  s
}

#' Coefficient of variation of the response at the control mean
#'
#' From each scenario row's family, `top` and dispersion, in the
#' parameterisations `part3_simulate()` draws from.
#' @param s A data frame of scenarios.
#' @return A numeric vector, one value per row.
#' @noRd
families_control_cv <- function(s) {
  vapply(seq_len(nrow(s)), function(k) {
    r <- s[k, ]
    p <- (1 - r$top) / (r$trials * r$top)
    switch(r$family,
           gaussian = r$sigma / r$top,
           gamma = 1 / sqrt(r$shape),
           negbinomial = sqrt(1 / r$top + 1 / r$shape),
           binomial = sqrt(p),
           beta_binomial = sqrt(p * (1 + (r$trials - 1) / (r$phi + 1))),
           stop("no coefficient of variation for family ", r$family, call. = FALSE))
  }, numeric(1))
}

#' The pipeline scenarios of the families analysis
#'
#' Eight base rows, each under both prior sets: T1 and T2 of the negative
#' binomial and beta-binomial designs, then of the `all` set at R15_r2_p70
#' (Part 2's arm B) and geo_r3_p70_log. `index` fixes the fit and weight
#' seeds: 321-324 and 325-328 for the families under the default and
#' regularising sets, 341-344 and 345-348 for the `all` set. `data_index`
#' fixes the datasets: the regularising family cells fit the default cells'
#' datasets, and both `all` cells fit the stored decline cell's, so that only
#' the prior set or the equation set differs. `comparator` is the Gaussian
#' decline-set scenario of the same design and prior set. An `all` cell takes
#' its comparator's fit seeds (`fit_index`), so that its decline equations
#' are the comparator's fits; its averaging seeds come from its own `index`.
#' `comparator_source` is the directory holding the comparator's outputs at
#' the production commit. Then the low-noise cell: the four negative binomial
#' rows with shape `families_nb_low$shape`, indices 329-332, and datasets of
#' their own, shared between the two prior sets. Do not reorder.
#' @noRd
families_scenarios <- function(design) {
  la <- logaxis_scenarios(design)
  cols <- names(la)
  geo <- la[la$cell == "geo_r3_p70_log", cols]
  fam <- rbind(families_family(geo, "negbinomial"), families_family(geo, "beta_binomial"))
  for (i in seq_len(nrow(fam))) {
    s <- as.list(fam[i, ])
    g <- as.list(geo[(i - 1L) %% nrow(geo) + 1L, ])
    if (!isTRUE(all.equal(part2_truth_all(s), part2_truth_all(g)))) {
      stop("the ", s$family, " truth of ", g$scenario, " changes its estimates",
           call. = FALSE)
    }
  }
  fam$scenario <- paste0(ifelse(fam$truth_model == "nec4param", "T1_", "T2_"), fam$cell)
  fam$model_set <- "decline"
  fam$base_scenario <- rep(geo$scenario, 2)
  all <- rbind(priorset_armb(design)[, cols], geo)
  all$phi <- NA_real_
  all$model_set <- "all"
  all$base_scenario <- all$scenario
  all$cell <- ifelse(all$cell == "R15_r2_p70", "R15_r2_p70_all", "geo_r3_p70_all_log")
  base <- rbind(fam, all[, names(fam)])
  base$base_cell <- c(rep("geo_r3_p70_log", 4), ifelse(all$scenario %in% c("B_T1", "B_T2"),
                                                       "R15_r2_p70", "geo_r3_p70_log"))
  base$base_prior_type <- c(rep(geo$prior_type, 2), all$prior_type)
  base$base_index <- c(rep(geo$index, 2), all$index)
  is_fam <- base$model_set == "decline"
  one_set <- function(set, index) {
    s <- base
    s$prior_type <- set
    s$cell <- paste0(s$cell, priorset_suffix(set))
    s$scenario <- paste0(ifelse(s$truth_model == "nec4param", "T1_", "T2_"), s$cell)
    s$index <- index
    s
  }
  uninf <- one_set("uninformative", ifelse(is_fam, 320L, 340L) + c(1:4, 1:4))
  reg <- one_set("regularizing", ifelse(is_fam, 324L, 344L) + c(1:4, 1:4))
  uninf$data_index <- ifelse(is_fam, uninf$index, base$base_index)
  reg$data_index <- uninf$data_index
  out <- rbind(uninf, reg)
  same <- out$base_prior_type == out$prior_type
  out$comparator <- ifelse(same, out$base_scenario,
                           paste0(ifelse(out$truth_model == "nec4param", "T1_", "T2_"),
                                  out$base_cell, priorset_suffix(out$prior_type)))
  # The stored cells are at the production commit in recfit's outputs.
  out$comparator_source <- ifelse(same, "recfit", "priorset")
  ix <- rbind(priorset_armb(design)[, c("scenario", "index")], la[, c("scenario", "index")],
              priorset_scenarios(design)[, c("scenario", "index")])
  out$fit_index <- ifelse(out$model_set == "all", ix$index[match(out$comparator, ix$scenario)],
                          out$index)
  if (anyNA(out$fit_index)) stop("an all cell has no comparator index", call. = FALSE)
  # Where the stored decline cell's outputs are, to confirm the `all` set
  # fitted its datasets.
  out$source <- ifelse(out$model_set != "all", NA_character_,
                       ifelse(out$base_cell == "R15_r2_p70", "part2/armB", "logaxis"))
  out$layout <- ifelse(out$base_cell == "R15_r2_p70", "part2", "part3")
  out$stored_scenario <- ifelse(out$model_set == "all", out$base_scenario, NA_character_)
  out$n_datasets <- families_n_datasets
  out$group <- 11L
  out$arm <- "F"
  low <- out[out$family == "negbinomial", ]
  if (!identical(low$index, c(321L, 322L, 325L, 326L))) {
    stop("the negative binomial rows are not those the low-noise cell copies", call. = FALSE)
  }
  low$shape <- families_nb_low$shape
  low$cell <- sub("_nb_log", paste0("_", families_nb_low$tag, "_log"), low$cell, fixed = TRUE)
  low$scenario <- sub("_nb_log", paste0("_", families_nb_low$tag, "_log"), low$scenario,
                      fixed = TRUE)
  low$index <- 329:332
  low$fit_index <- low$index
  low$data_index <- c(329L, 330L, 329L, 330L)
  out <- rbind(out, low)
  out <- out[order(out$index), ]
  rownames(out) <- NULL
  out
}

#' One families pipeline scenario as a list
#' @noRd
families_scenario <- function(design, id) {
  sc <- families_scenarios(design)
  row <- sc[sc$scenario == id, , drop = FALSE]
  if (nrow(row) != 1L) stop("unknown scenario ", id, call. = FALSE)
  as.list(row)
}

#' Output file of the stored decline-set dataset an `all` scenario fits
#'
#' `NA` for the family scenarios, which have no stored cell.
#' @noRd
families_stored_path <- function(divsens, spec, rep) {
  if (is.na(spec$source)) return(NA_character_)
  priorset_stored_path(divsens, spec, rep)
}

#' Weights of every rule's average, for `part3_run_rep(extra = )`
#'
#' @param sets The fitted sets of both routes; `routes` their averages, made
#'   with `keep_lpd = TRUE`.
#' @return A list of `weights` (one row per route, rule and equation
#'   averaged, with the weight the average gave it), and by route the
#'   pointwise LOO elpd of each equation (`lpd`) and the weighting method
#'   (`weight_controls`), from which the collate rebuilds the weights.
#' @noRd
families_rule_weights <- function(sets, routes) {
  w <- lapply(names(routes), function(r) {
    d <- families_route_weights(sets[[r]], routes[[r]]$avg, routes[[r]]$lpd)
    if (NROW(d)) cbind(route = r, d, stringsAsFactors = FALSE)
  })
  list(weights = dplyr::bind_rows(w),
       lpd = lapply(routes, `[[`, "lpd"),
       weight_controls = lapply(sets, function(x) {
         if (inherits(x, "bayesmanecfit")) weight_controls(x)
       }))
}

#' Weights of each rule's average for one route
#'
#' Rebuilds them as `rule_averages()` drew them: the stored weights where a
#' rule drops nothing, 1 where one equation passes, otherwise
#' `reweighted_index()` at the rule's seed. Stops if the rebuilt draw seed
#' differs from the average's, which would mean the weights differ too.
#' @param lpd Named list, one element per equation in the order of
#'   `sampling_table()`, of `lpd` and `ndraws`.
#' @noRd
families_route_weights <- function(x, avg, lpd) {
  stored <- stored_index(x)
  ctl <- if (inherits(x, "bayesmanecfit")) weight_controls(x)
  rows <- lapply(seq_len(nrow(avg)), function(k) {
    a <- avg[k, ]
    if (identical(a$status, "all_failed")) return(NULL)
    dropped <- if (nzchar(a$models_dropped)) {
      strsplit(a$models_dropped, ",", fixed = TRUE)[[1]]
    } else {
      character()
    }
    pass <- setdiff(names(lpd), dropped)
    wi <- if (!length(dropped)) {
      stored$wi[pass]
    } else if (identical(a$status, "single")) {
      stats::setNames(1, pass)
    } else {
      rw <- reweighted_index(lpd, pass, ctl, a$seed)
      if (!isTRUE(abs(rw$draw_seed - a$draw_seed) < 0.5)) {
        stop("the rebuilt weights of rule ", a$rule, " differ from its average's",
             call. = FALSE)
      }
      rw$wi
    }
    data.frame(rule = a$rule, status = a$status, model = names(wi), wi = unname(wi),
               stringsAsFactors = FALSE)
  })
  dplyr::bind_rows(rows)
}

#' The SBC cells of the families analysis
#'
#' Part 4's seven equations at the negative binomial and beta-binomial
#' designs, under each prior set, with truths drawn from that set's priors.
#' `cell_index` 741 to 768 fixes the seeds as in Part 4 (plan section 1): do
#' not reorder. `source` and `n_draws` are as in `sbc2_cells()`.
#' @noRd
families_sbc_cells <- function() {
  g <- expand.grid(equation = part4_sbc_equations,
                   prior_type = c("uninformative", "regularizing"),
                   family = c("negbinomial", "beta_binomial"), stringsAsFactors = FALSE)
  g$design <- paste0("geo_r3_p70_", unname(families_tag[g$family]), "_log",
                     priorset_suffix(g$prior_type))
  g$cell <- paste(g$design, g$equation, sep = "__")
  g$cell_index <- 740L + seq_len(nrow(g))
  g$scale <- "log1p"
  g$trials <- ifelse(g$family == "beta_binomial", families_bb$trials, NA_integer_)
  g$source <- "families"
  g$n_draws <- families_n_draws
  g[, c("cell", "equation", "design", "cell_index", "family", "scale", "trials",
        "prior_type", "source", "n_draws")]
}

#' Prior on the dispersion of an SBC cell
#'
#' brms's defaults for `shape` and `phi` would give data far noisier than the
#' records', as its default on `sigma` would (`part4_sigma_prior`), so the
#' prior is lognormal on the family's value with a log-scale SD of 0.5.
#' @noRd
families_dispersion_prior <- function(family) {
  v <- if (family == "negbinomial") families_nb$shape else families_bb$phi
  sprintf("lognormal(%.6g, 0.5)", log(v))
}

#' Design of a families SBC cell, in the form of `part5_sbc_design()`
#'
#' Dataset 0 of the design's T1 scenario under the cell's prior set fixes the
#' priors, as Part 4 takes the T1 scenario of each design. `xform` returns the
#' estimates to concentration before they are ranked.
#' @noRd
families_sbc_design <- function(design, cell) {
  spec <- families_scenario(design, paste0("T1_", cell$design))
  offset <- spec$offset
  conc <- rep(part3_levels(design, spec$levels), each = spec$n_rep)
  x <- log1p(conc / offset)
  list(spec = spec, prior_type = spec$prior_type, family = spec$family,
       trials = as.integer(spec$trials), log1p = TRUE, offset = offset, conc = conc,
       x = x, grid = seq(min(x), max(x), length.out = 500),
       xform = function(z) offset * expm1(z),
       dispersion = if (spec$family == "negbinomial") "shape" else "phi",
       dispersion_prior = families_dispersion_prior(spec$family),
       d0 = part3_simulate(spec, design, 0))
}

#' Problems with one families pipeline output, other than its definition
#'
#' Checks what `guard_outputs()` does not: that the output holds every field
#' the collate reads; that `avg` has each rule of `rules` once on each route
#' and `eq` every equation of `diag_primary` on each route; that each
#' equation's `div_ratio` is `n_div / ndraws`; and, for each route and rule,
#' that the equations dropped are those failing the rule in `eq`, that
#' `n_pass`, `status` and `weight_removed` follow from them, and that the
#' stored weights are the average's. Weights of a rule that drops nothing
#' must be `eq$wi_full`; those of a reweighted rule are rebuilt from `lpd`,
#' `weight_controls` and the rule's seed, whose draw seed must also match.
#' Needs bayesnec. Run `guard_rules()` on `eq` as well.
#' @return A character vector, empty when the output is consistent.
#' @noRd
families_output_problems <- function(o, rules = part3_rules()) {
  need <- c("spec", "truth", "seed", "data_seed", "data", "diag_primary", "eq", "avg",
            "weights", "lpd", "weight_controls")
  lack <- need[vapply(need, function(k) is.null(o[[k]]), logical(1))]
  if (length(lack)) return(paste("lacks", paste(lack, collapse = ", ")))
  why <- character()
  routes <- c("primary", "refit")
  key <- paste(o$avg$route, o$avg$rule)
  want <- paste(rep(routes, each = nrow(rules)), rules$rule)
  if (anyDuplicated(key) || !setequal(key, want)) {
    why <- c(why, "averages are not each rule once on each route")
  }
  models <- o$diag_primary$model
  for (r in routes) {
    on_route <- o$eq$model[o$eq$route == r]
    if (!setequal(on_route, models) || anyDuplicated(on_route)) {
      why <- c(why, paste("the", r, "equations are not those fitted"))
    }
    if (!identical(sort(names(o$lpd[[r]])), sort(models))) {
      why <- c(why, paste("the", r, "lpd does not name the equations fitted"))
    }
  }
  if (length(why)) return(why)
  if (any(abs(o$eq$div_ratio - o$eq$n_div / o$eq$ndraws) > 1e-12)) {
    why <- c(why, "div_ratio is not n_div / ndraws")
  }
  for (k in seq_len(nrow(o$avg))) {
    a <- o$avg[k, ]
    e <- o$eq[o$eq$route == a$route, ]
    w <- o$weights[o$weights$route == a$route & o$weights$rule == a$rule, ]
    where <- paste(a$route, a$rule)
    fail <- e$model[!e[[paste0("pass_", a$rule)]]]
    dropped <- if (nzchar(a$models_dropped)) {
      strsplit(a$models_dropped, ",", fixed = TRUE)[[1]]
    } else {
      character()
    }
    pass <- setdiff(names(o$lpd[[a$route]]), dropped)
    status <- if (!length(pass)) "all_failed" else if (length(pass) == 1L && length(dropped)) {
      "single"
    } else {
      "ok"
    }
    if (!setequal(dropped, fail) || a$n_pass != length(pass) || a$status != status) {
      why <- c(why, paste(where, "drops other equations than the rule fails"))
      next
    }
    removed <- sum(e$wi_full[e$model %in% dropped])
    if (abs(a$weight_removed - removed) > 1e-10) {
      why <- c(why, paste(where, "weight_removed is not that of the equations dropped"))
    }
    if (status == "all_failed") {
      if (nrow(w)) why <- c(why, paste(where, "weights an average that drops every equation"))
      next
    }
    target <- if (!length(dropped)) {
      stats::setNames(e$wi_full, e$model)
    } else if (status == "single") {
      stats::setNames(1, pass)
    } else {
      rw <- reweighted_index(o$lpd[[a$route]], pass, o$weight_controls[[a$route]], a$seed)
      if (!guard_same_seed(rw$draw_seed, a$draw_seed)) {
        why <- c(why, paste(where, "draw seed differs from the weights rebuilt"))
      }
      rw$wi
    }
    if (!setequal(w$model, names(target)) || anyDuplicated(w$model) ||
          any(abs(w$wi - target[w$model]) > 1e-10)) {
      why <- c(why, paste(where, "weights differ from the average's"))
    }
  }
  why
}

#' Whether an `all` output's decline equations are its comparator's fits
#'
#' Compares the diagnostics and stage of each equation the two fit, on both
#' routes, with the comparator's output of the same dataset in
#' `<divsens>/<comparator_source>/out/`. With `models`, only those equations
#' are compared.
#' @return A list of `status` ("match", "differ" or "missing") and `why`.
#' @noRd
families_comparator_match <- function(o, def, divsens, models = NULL) {
  path <- file.path(divsens, def$comparator_source, "out", def$comparator,
                    sprintf("rep_%03d.rds", o$rep))
  if (!file.exists(path)) return(list(status = "missing", why = path))
  cmp <- readRDS(path)$eq
  if (!is.null(models)) cmp <- cmp[cmp$model %in% models, ]
  cols <- c("n_div", "ndraws", "max_rhat", "min_ess")
  why <- character()
  for (r in c("primary", "refit")) {
    a <- o$eq[o$eq$route == r, ]
    b <- cmp[cmp$route == r, ]
    shared <- intersect(a$model, b$model)
    if (!setequal(shared, b$model)) {
      why <- c(why, paste(r, "lacks some of the comparator's equations"))
    }
    x <- a[match(shared, a$model), ]
    y <- b[match(shared, b$model), ]
    off <- shared[x$stage != y$stage |
                    apply(abs(as.matrix(x[, cols]) - as.matrix(y[, cols])) >
                            1e-10 * pmax(1, abs(as.matrix(y[, cols]))), 1, any)]
    if (length(off)) why <- c(why, paste(r, paste(off, collapse = ",")))
  }
  list(status = if (length(why)) "differ" else "match", why = why)
}

#' Problems with the ranks and diagnostics of one SBC run
#'
#' Each rank must lie between the number of thinned draws below the truth and
#' that number plus the ties, as `part4_rank()` draws it, and each
#' `div_ratio` must be `n_div / ndraws`.
#' @return A character vector, empty when the run is consistent.
#' @noRd
families_sbc_problems <- function(o) {
  why <- character()
  if (!is.null(o$diag) && any(abs(o$diag$div_ratio - o$diag$n_div / o$diag$ndraws) > 1e-12)) {
    why <- c(why, "div_ratio is not n_div / ndraws")
  }
  if (is.null(o$ranks)) return(why)
  for (k in seq_len(nrow(o$ranks))) {
    rk <- o$ranks[k, ]
    th <- o$thin[[rk$route]][[rk$quantity]]
    if (is.null(th)) {
      why <- c(why, paste(rk$route, rk$quantity, "has no thinned draws"))
      next
    }
    below <- sum(th < rk$truth, na.rm = TRUE)
    if (rk$rank < below || rk$rank > below + sum(th == rk$truth, na.rm = TRUE)) {
      why <- c(why, paste(rk$route, rk$quantity, "rank differs from its draws"))
    }
  }
  why
}
