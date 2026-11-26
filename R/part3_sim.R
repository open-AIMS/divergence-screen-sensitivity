# Scenarios, rules and seeds of Part 3, which repeats Part 2's model-set arm
# (arm B) at other designs. Truths keep R15's top, beta, nec and ec50; only the
# lower plateau, the replication and the spacing of the design change.

#' The rules of Part 3: Part 2's five, then six wider cutoffs
#'
#' The first five rows are `divergence_rules()`, in its order, so that their
#' seeds and results are those of Part 2.
#' @noRd
part3_rules <- function() {
  rbind(divergence_rules(), data.frame(
    rule = c("p0500", "p1000", "p2000", "p5000", "p10000", "p20000"),
    div_max = c(0.005, 0.01, 0.02, 0.05, 0.1, 0.2),
    stringsAsFactors = FALSE
  ))
}

#' Seeds of the reweighted averages, one per rule
#'
#' Rules 1 to 5 take Part 2's seeds (`part2_avg_seeds()`); the added rules take
#' 50 more, so that no seed is shared between a route and a rule.
#' @noRd
part3_avg_seeds <- function(spec, rep, route_i, rules = part3_rules()) {
  j <- seq_len(nrow(rules))
  base <- 5e8 + spec$index * 1e5 + rep * 100 + route_i * 10
  stats::setNames(ifelse(j <= 5, base + j, base + 50 + (j - 5)), rules$rule)
}

#' Concentration levels of a design
#'
#' @param design The Part 2 design list (R15's levels).
#' @param id `"R15"` or `"geo"`.
#' @noRd
part3_levels <- function(design, id) {
  switch(id,
    R15 = design$levels,
    # A control and a geometric series ending at the highest concentration.
    geo = c(0, 1 / part3_geo$ratio^((part3_geo$n_conc - 2):0)),
    # Part 4: the binomial records' full-decline design, and the Gamma
    # records' design (normalised levels, as in data/part3/designs.rds).
    binfull = c(0, 1 / 12, 1 / 6, 1 / 3, 2 / 3, 1),
    gamlog = c(0, 0.001, 0.01, 0.1, 0.5, 1),
    # The dense and fine designs; need R/dense.R.
    dense = c(0, dense_levels()),
    fine = c(0, dense_levels(fine_ratio, fine_n_conc)),
    stop("unknown levels ", id, call. = FALSE)
  )
}

#' Spacing of the geometric design: the most common ratio and number of levels
#' among the records (data/part3/designs.rds)
#' @noRd
part3_geo <- list(ratio = 2, n_conc = 6L)

#' The scenarios of Part 3
#'
#' One row per truth and design. `prior_type` follows the reanalysis: the
#' regularising set where some concentration has fewer than three
#' observations. `group` is the order of priority. `index` fixes the seeds, so
#' do not reorder the rows.
#' @noRd
part3_scenarios <- function(design, adequate_rep = 3L) {
  t1 <- design$truth$nec4param
  t2 <- design$truth$ecxll4
  ra <- paste0("r", adequate_rep)
  cells <- data.frame(
    code = c("R15_r2_full", paste0("R15_", ra, "_p70"), paste0("geo_", ra, "_p70"),
             "geo_r2_p70", paste0("R15_", ra, "_full"), paste0("geo_", ra, "_full")),
    levels = c("R15", "R15", "geo", "geo", "R15", "geo"),
    n_rep = c(2L, adequate_rep, adequate_rep, 2L, adequate_rep, adequate_rep),
    plateau = c("full", "0.70", "0.70", "0.70", "full", "full"),
    group = c(1L, 2L, 3L, 4L, 5L, 5L),
    stringsAsFactors = FALSE
  )
  out <- do.call(rbind, lapply(seq_len(nrow(cells)), function(i) {
    cl <- cells[i, ]
    full <- identical(cl$plateau, "full")
    data.frame(
      scenario = paste0(c("T1_", "T2_"), cl$code),
      cell = cl$code, truth_model = c("nec4param", "ecxll4"),
      levels = cl$levels, n_rep = cl$n_rep, plateau = cl$plateau,
      group = cl$group,
      top = c(t1[["top"]], t2[["top"]]),
      bot = if (full) c(0, 0) else c(t1[["bot"]], t2[["bot"]]),
      beta = c(t1[["beta"]], t2[["beta"]]),
      nec = c(t1[["nec"]], NA_real_), ec50 = c(NA_real_, t2[["ec50"]]),
      sigma = c(t1[["sigma"]], t2[["sigma"]]),
      prior_type = if (cl$n_rep < 3) "regularizing" else "uninformative",
      index = 200L + 2L * (i - 1L) + 1:2,
      stringsAsFactors = FALSE
    )
  }))
  out$family <- "gaussian"
  out$shape <- NA_real_
  # Group 6: the Gamma counterpart of geo_r3_p70. Only the family changes; the
  # shape gives the control the residual CV of R15's fit (sigma / top), so the
  # variance falls with the mean along the curve. Indices 213 and 214 belonged
  # to a cancelled design and are not reused.
  gam <- out[out$cell == paste0("geo_", ra, "_p70"), ]
  gam$scenario <- paste0(gam$scenario, "_gam")
  gam$cell <- paste0(gam$cell, "_gam")
  gam$group <- 6L
  gam$family <- "gamma"
  gam$shape <- (gam$top / gam$sigma)^2
  gam$sigma <- NA_real_
  gam$index <- 215:216
  out <- rbind(out, gam)
  rownames(out) <- NULL
  out$arm <- "C"
  out
}

#' Family object of a scenario
#'
#' A variable holding a family object keeps its link in `bnec()`, so the
#' identity link of the records is passed explicitly.
#' @noRd
part3_family <- function(spec) {
  switch(if (is.null(spec$family)) "gaussian" else spec$family,
    gamma = stats::Gamma(link = "identity"),
    binomial = stats::binomial(link = "identity"),
    negbinomial = brms::negbinomial(link = "identity"),
    beta_binomial = brms::beta_binomial(link = "identity"),
    stats::gaussian()
  )
}

#' Equation set of a scenario: its `model_set`, or the decline set
#' @noRd
part3_model_set <- function(spec) {
  ms <- spec$model_set
  if (is.null(ms) || is.na(ms)) "decline" else ms
}

#' Whether a scenario is fitted by `part3_bnec_family()`
#'
#' Part 2's route, `part2_bnec()`, fits only the Gaussian decline set on
#' concentration.
#' @noRd
part3_by_family <- function(spec) {
  spec$family %in% c("gamma", "binomial", "negbinomial", "beta_binomial") ||
    identical(spec$x_fit, "log1p") || !identical(part3_model_set(spec), "decline")
}

#' Model formula of a scenario's equation set
#'
#' A binomial or beta-binomial response carries its trials; a design fitted on
#' the log1p scale (Part 4) uses the column `log_conc`, as the reanalysis
#' records did.
#' @noRd
part3_formula <- function(spec) {
  x <- if (identical(spec$x_fit, "log1p")) "log_conc" else "conc"
  y <- if (isTRUE(spec$family %in% c("binomial", "beta_binomial"))) {
    "response | trials(trials)"
  } else {
    "response"
  }
  stats::as.formula(paste0(y, ' ~ crf(', x, ', model = "', part3_model_set(spec), '")'))
}

#' One scenario as a list
#' @noRd
part3_scenario <- function(design, id, adequate_rep = 3L) {
  sc <- part3_scenarios(design, adequate_rep)
  row <- sc[sc$scenario == id, , drop = FALSE]
  if (nrow(row) != 1L) stop("unknown scenario ", id, call. = FALSE)
  as.list(row)
}

#' Seed of one dataset of a scenario
#'
#' A prior-set variant (R/priorset.R) sets `data_index` to its stored cell's
#' index, so that it fits the stored cell's datasets; its fit seeds still come
#' from its own `index`.
#' @noRd
part3_data_seed <- function(spec, rep) {
  idx <- if (is.null(spec$data_index) || is.na(spec$data_index)) spec$index else
    spec$data_index
  as.integer(idx * 1000L + rep)
}

#' Simulate one dataset of a Part 3 scenario
#' @noRd
part3_simulate <- function(spec, design, rep) {
  conc <- rep(part3_levels(design, spec$levels), each = spec$n_rep)
  set.seed(part3_data_seed(spec, rep), kind = "Mersenne-Twister",
           normal.kind = "Inversion", sample.kind = "Rejection")
  mu <- part2_mean(conc, spec)
  if (identical(spec$family, "binomial")) {
    trials <- rep(as.integer(spec$trials), length(conc))
    out <- data.frame(conc = conc, response = stats::rbinom(length(conc), trials, mu),
                      trials = trials)
  } else if (identical(spec$family, "beta_binomial")) {
    # brms's parameterisation: a beta of mean mu and precision phi.
    trials <- rep(as.integer(spec$trials), length(conc))
    p <- stats::rbeta(length(conc), mu * spec$phi, (1 - mu) * spec$phi)
    out <- data.frame(conc = conc, response = stats::rbinom(length(conc), trials, p),
                      trials = trials)
  } else if (identical(spec$family, "negbinomial")) {
    out <- data.frame(conc = conc, response = stats::rnbinom(length(conc),
                                                             size = spec$shape, mu = mu))
  } else {
    y <- if (identical(spec$family, "gamma")) {
      stats::rgamma(length(conc), shape = spec$shape, rate = spec$shape / mu)
    } else {
      stats::rnorm(length(conc), mu, spec$sigma)
    }
    out <- data.frame(conc = conc, response = y)
  }
  if (identical(spec$x_fit, "log1p")) out$log_conc <- log1p(out$conc / spec$offset)
  out
}

#' Fixed priors of a scenario, from dataset 0
#' @noRd
part3_priors <- function(spec, design) {
  d0 <- part3_simulate(spec, design, 0)
  if (part3_by_family(spec)) {
    fam <- part3_family(spec)
    return(bayesnec::get_priors(part3_formula(spec), data = d0,
                                family = fam, prior_type = spec$prior_type))
  }
  bayesnec::get_priors(part2_formula("decline"), data = d0,
                       family = stats::gaussian(), prior_type = spec$prior_type)
}

#' Fit the decline set to a dataset of a Gamma scenario
#'
#' As `part2_bnec()`, with the scenario's family.
#' @noRd
part3_bnec_family <- function(data, prior, seed, spec, cores = 4) {
  set.seed(seed)
  fam <- part3_family(spec)
  bayesnec::bnec(part3_formula(spec), data = data, family = fam,
                 prior = prior, prior_type = spec$prior_type, seed = seed,
                 backend = "cmdstanr", cores = cores, refresh = 0, silent = 2)
}
