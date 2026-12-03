# Part 5: SBC of the NSEC at Part 4's Gaussian cells, and SBC at the binomial
# one-observation full-decline design on the concentration and log1p scales.
#
# Builds on R/part4_sbc.R. Each fit also stores its thinned posterior draws
# (the L draws used for ranks) and the NSEC reference, so that any function of
# the parameters can be scored later without refitting.

#' Equations of the NSEC cells and of the binomial cells
#' @noRd
part5_nsec_equations <- c("nec4param", "ecx4param", "ecxll4", "ecxwb1", "ecxexp")
part5_bin_equations <- c("nec4param", "ecxll4", "ecxll3", "nec3param", "ecxsigm")

#' Normalised offset of the log1p scale of the binomial cells
#'
#' The offset of the three binomial records with the levels of binfull_r1_full,
#' divided by their highest tested concentration and rounded to two
#' significant figures. The unrounded value stays in the key.
#' @noRd
part5_binfull_offset <- 0.083

#' The Part 5 SBC cells in order of their seed index
#'
#' The NSEC cells keep the names and `cell_index` of Part 4, so that their
#' data, prior draws and fits repeat Part 4's. The binomial cells take
#' `cell_index` 101 to 120. `cell_index` fixes the seeds: do not reorder.
#' @noRd
part5_cells <- function() {
  p4 <- part4_sbc_cells()
  g <- p4[p4$equation %in% part5_nsec_equations, ]
  g$family <- "gaussian"
  g$scale <- "conc"
  g$trials <- NA_integer_
  b <- expand.grid(equation = part5_bin_equations, scale = c("log1p", "conc"),
                   trials = c(15L, 60L), stringsAsFactors = FALSE)
  b$design <- paste0("binfull_t", b$trials, "_", b$scale)
  b$cell <- paste(b$design, b$equation, sep = "__")
  b$cell_index <- 100L + seq_len(nrow(b))
  b$family <- "binomial"
  out <- rbind(g[, names(b)], b)
  rownames(out) <- NULL
  out
}

#' Design of a Part 5 cell
#'
#' @return A list of `spec`, `prior_type`, `family`, `conc` (the design
#'   concentrations with replicates), `x` (the fitted predictor), `grid` (the
#'   500-point grid that `ecx()` and `nsec()` read), `trials`, `log1p`,
#'   `offset` and `d0` (the dataset that sets the priors).
#' @noRd
part5_sbc_design <- function(design, cell) {
  if (identical(cell$family, "gaussian")) {
    dd <- part4_sbc_design(design, cell$design)
    dd$family <- "gaussian"
    dd$x <- dd$conc
    dd$log1p <- FALSE
    dd$trials <- NA_integer_
    dd$offset <- NA_real_
  } else {
    spec <- part4_scenario(design, "T1_binfull_r1_full")
    spec$trials <- cell$trials
    dd <- list(spec = spec, prior_type = "uninformative", family = "binomial",
               trials = as.integer(cell$trials), log1p = cell$scale == "log1p",
               offset = NA_real_)
    if (dd$log1p) {
      if (is.na(part5_binfull_offset)) stop("set part5_binfull_offset", call. = FALSE)
      dd$spec$x_fit <- "log1p"
      dd$spec$offset <- dd$offset <- part5_binfull_offset
    }
    dd$conc <- rep(part3_levels(design, spec$levels), each = spec$n_rep)
    dd$x <- if (dd$log1p) log1p(dd$conc / dd$offset) else dd$conc
    dd$d0 <- part3_simulate(dd$spec, design, 0)
  }
  dd$grid <- seq(min(dd$x), max(dd$x), length.out = 500)
  dd
}

#' Formula of one equation for a Part 5 design
#' @noRd
part5_formula <- function(eq, dd) {
  if (identical(dd$family, "gaussian") && !isTRUE(dd$log1p)) return(part2_formula(eq))
  x <- if (dd$log1p) "log_conc" else "conc"
  y <- if (isTRUE(dd$family %in% c("binomial", "beta_binomial"))) {
    "response | trials(trials)"
  } else {
    "response"
  }
  stats::as.formula(paste0(y, " ~ crf(", x, ", model = ", deparse(eq), ")"))
}

#' Family of a Part 5 design
#' @noRd
part5_family <- function(dd) {
  switch(if (is.null(dd$family)) "gaussian" else dd$family,
    binomial = stats::binomial(link = "identity"),
    negbinomial = brms::negbinomial(link = "identity"),
    beta_binomial = brms::beta_binomial(link = "identity"),
    stats::gaussian()
  )
}

#' Fixed prior of a Part 5 cell
#'
#' The Gaussian cells add the explicit `sigma` prior of Part 4. The binomial
#' priors from `get_priors()` already name every parameter. A design with
#' `dispersion_prior` (R/families.R) adds it on its `dispersion` parameter,
#' which `get_priors()` leaves to brms. A design with `beta_prior`
#' (R/betaprior.R) puts the equation's entry in place of its prior on `beta`.
#' @noRd
part5_sbc_prior <- function(eq, dd) {
  p <- if (identical(dd$family, "gaussian")) {
    part4_sbc_prior(eq, dd, part5_formula(eq, dd))
  } else {
    q <- suppressMessages(bayesnec::get_priors(part5_formula(eq, dd), data = dd$d0,
                                               family = part5_family(dd),
                                               prior_type = dd$prior_type))
    if (!is.null(dd$dispersion_prior)) {
      q <- q + brms::prior_string(dd$dispersion_prior, class = dd$dispersion)
    }
    q
  }
  if (eq %in% names(dd$beta_prior)) {
    k <- which(p$class == "b" & p$nlpar == "beta")
    if (length(k) != 1L) stop(eq, " has no single prior on beta to replace", call. = FALSE)
    p$prior[k] <- dd$beta_prior[[eq]]
  }
  p
}

#' Fit one equation to one dataset with a cell's fixed prior
#' @noRd
part5_sbc_bnec <- function(eq, data, prior, dd, seed, cores = 4, ...) {
  set.seed(seed)
  bayesnec::bnec(part5_formula(eq, dd), data = data, family = part5_family(dd),
                 prior = prior, prior_type = dd$prior_type, seed = seed,
                 backend = "cmdstanr", cores = cores, refresh = 0, silent = 2, ...)
}

#' Prior draws of a cell, as `part4_sbc_prior_draws()` makes them
#'
#' Used for the binomial cells and the log-axis Gaussian cells; `sigma`,
#' `shape` or `phi` is drawn where the family has it.
#' @noRd
part5_sbc_prior_draws <- function(eq, dd, seed, cores = 4) {
  prior <- part5_sbc_prior(eq, dd)
  fit0 <- part5_sbc_bnec(eq, dd$d0, prior, dd, seed, cores)
  ps <- as.data.frame(brms::prior_summary(fit0$fit))
  # Stan's own initialisation; the dataset-0 inits fit the data, not the prior.
  pf <- stats::update(bayesnec::pull_brmsfit(fit0), sample_prior = "only",
                      chains = 4, iter = 2000, warmup = 1000, seed = seed,
                      init = "random", cores = cores, refresh = 0, silent = 2)
  dr <- as.data.frame(posterior::as_draws_df(pf))
  pars <- c(grep("^b_.*_Intercept$", names(dr), value = TRUE),
            intersect(c("sigma", "shape", "phi"), names(dr)))
  keep <- seq(8L, nrow(dr), by = 8L)
  ess <- vapply(pars, function(p) posterior::ess_bulk(
    posterior::extract_variable_matrix(posterior::as_draws_df(pf), p)), numeric(1))
  list(prior = prior, prior_summary = ps, draws = dr[keep, pars, drop = FALSE],
       ess = ess, stancode_md5 = part2_stancode_md5(fit0))
}

#' Simulated data of one SBC draw
#'
#' The Gaussian data repeat Part 4's exactly: the same seed, then one rnorm()
#' call. The binomial data draw one count per concentration; the
#' beta-binomial data draw the probability first, as `part3_simulate()` does.
#' @noRd
part5_sbc_data <- function(eq, theta, dd, seed) {
  set.seed(seed, kind = "Mersenne-Twister", normal.kind = "Inversion",
           sample.kind = "Rejection")
  mu <- part4_curve(eq, theta, dd$x)
  if (identical(dd$family, "gaussian")) {
    out <- data.frame(conc = dd$conc,
                      response = stats::rnorm(length(dd$conc), mu, theta$sigma))
  } else if (identical(dd$family, "negbinomial")) {
    out <- data.frame(conc = dd$conc, response = stats::rnbinom(length(dd$conc),
                                                                size = theta$shape, mu = mu))
  } else if (identical(dd$family, "beta_binomial")) {
    trials <- rep(dd$trials, length(dd$conc))
    p <- stats::rbeta(length(dd$conc), mu * theta$phi, (1 - mu) * theta$phi)
    out <- data.frame(conc = dd$conc, response = stats::rbinom(length(dd$conc), trials, p),
                      trials = trials)
  } else {
    trials <- rep(dd$trials, length(dd$conc))
    out <- data.frame(conc = dd$conc,
                      response = stats::rbinom(length(dd$conc), trials, mu),
                      trials = trials)
  }
  if (isTRUE(dd$log1p)) out$log_conc <- dd$x
  out
}

#' True EC10 and range EC50 of one parameter draw on a cell's grid
#'
#' As `part4_true_ecx()`, on the grid of the fitted predictor.
#' @noRd
part5_true_ecx <- function(eq, theta, grid) {
  y <- part4_curve(eq, theta, grid)
  control <- part4_curve(eq, theta, grid[1])
  one <- function(val, type) {
    v <- bayesnec:::ecx_from_posterior(matrix(y, nrow = 1), grid, val, type,
                                       control, NA_real_)
    below <- isTRUE(attr(v, "below_range")[1])
    v <- as.numeric(v)
    if (is.na(v)) if (below) -Inf else Inf else v
  }
  c(ec10 = one(10, "absolute"), ec50r = one(50, "range"))
}

#' NSEC of curves read against a fixed reference, by nsec()'s own rule
#'
#' `curves` has one row per curve on `grid`, whose first point is the control.
#' A curve that never falls below the reference is Inf and one that is below
#' it before the grid begins is -Inf, as `nsec(posterior = TRUE)` returns them.
#' @noRd
part5_nsec_values <- function(curves, reference, grid) {
  v <- bayesnec:::nsec_from_posterior(curves, reference, grid, grid[1],
                                      curves[, 1])
  below <- attr(v, "below_range")
  out <- as.numeric(v)
  out[is.na(out) & below] <- -Inf
  out[is.na(out)] <- Inf
  out
}

#' Mean curves of parameter draws on a grid, one row per draw
#' @noRd
part5_curve_matrix <- function(eq, dr, grid) {
  theta <- as.list(dr)
  vapply(grid, function(x) part4_curve(eq, theta, x), numeric(nrow(dr)))
}

#' Ranks, thinned draws and the NSEC of one fit
#'
#' The NSEC reference is the lower 1% quantile of the posterior of the control
#' mean, as `nsec()` sets it with its defaults. The true NSEC is where the
#' true curve crosses that same reference, so it depends on the data as well
#' as on the truth; its rank is still uniform under a correct sampler.
#' `nsec_check` compares the NSEC draws rebuilt here with `nsec()`'s own.
#' @noRd
part5_fit_ranks <- function(fit, eq, theta, seed, dd) {
  dr <- as.data.frame(posterior::as_draws_df(fit$fit))
  pars <- names(theta)
  n <- nrow(dr)
  idx <- unique(round(seq(1, n, length.out = part4_sbc_L)))
  q <- function(expr) suppressWarnings(suppressMessages(expr))
  ec10 <- as.numeric(q(bayesnec::ecx(fit, ecx_val = 10, posterior = TRUE)))
  ec50r <- as.numeric(q(bayesnec::ecx(fit, ecx_val = 50, type = "range",
                                      posterior = TRUE)))
  nsec <- as.numeric(q(bayesnec::nsec(fit, posterior = TRUE)))
  curves <- part5_curve_matrix(eq, dr[, pars[pars != "sigma"], drop = FALSE],
                               dd$grid)
  reference <- stats::quantile(curves[, 1], 0.01, names = FALSE)
  mine <- part5_nsec_values(curves, reference, dd$grid)
  same_class <- (is.finite(mine) == is.finite(nsec)) &
    (!is.finite(mine) | abs(mine - nsec) < 1e-8)
  true_curve <- matrix(part4_curve(eq, theta, dd$grid), nrow = 1)
  truths <- c(unlist(theta), part5_true_ecx(eq, theta, dd$grid),
              nsec = part5_nsec_values(true_curve, reference, dd$grid))
  draws <- c(lapply(pars, function(p) dr[[p]]), list(ec10, ec50r, nsec))
  names(draws) <- names(truths)
  # A design with `xform` scores its locations and estimates as concentrations.
  # The transformation is increasing, so the ranks do not change.
  if (!is.null(dd$xform)) {
    loc <- intersect(c("b_nec_Intercept", "b_ec50_Intercept", "ec10", "ec50r", "nsec"),
                     names(truths))
    back <- function(v) {
      f <- is.finite(v)
      v[f] <- dd$xform(v[f])
      v
    }
    truths[loc] <- back(truths[loc])
    draws[loc] <- lapply(draws[loc], back)
  }
  # Tie-break in Part 4's order, with the NSEC last, so that the Part 4
  # quantities of a repeated Gaussian fit get Part 4's ranks.
  set.seed(seed)
  ranks <- do.call(rbind, lapply(names(truths), function(nm) {
    r <- part4_rank(draws[[nm]], truths[[nm]], idx)
    data.frame(quantity = nm, truth = truths[[nm]], rank = r[["rank"]],
               L = length(idx), cov50 = as.logical(r[["cov50"]]),
               cov80 = as.logical(r[["cov80"]]), cov95 = as.logical(r[["cov95"]]),
               p_cens = mean(!is.finite(draws[[nm]])), stringsAsFactors = FALSE)
  }))
  ranks$quantity <- sub("^b_(.*)_Intercept$", "\\1", ranks$quantity)
  thin <- as.data.frame(lapply(draws, function(d) d[idx]))
  names(thin) <- sub("^b_(.*)_Intercept$", "\\1", names(thin))
  list(ranks = ranks, thin = thin, nsec_ref = reference,
       nsec_check = c(n = n, mismatch = sum(!same_class),
                      max_diff = max(c(0, abs(mine - nsec)[is.finite(mine) &
                                                              is.finite(nsec)]))))
}

#' One Part 5 SBC draw: simulate, fit, refit where it fails 0.125%, rank both
#'
#' Returns Part 4's fields, plus `thin`, `nsec_ref` and `nsec_check` by route.
#' @noRd
part5_sbc_one <- function(cell, dd, pd, i, cores = 4) {
  eq <- cell$equation
  theta <- as.list(pd$draws[i, , drop = FALSE])
  seeds <- part4_sbc_seeds(cell$cell_index, i)
  data <- part5_sbc_data(eq, theta, dd, seeds[["data"]])
  y <- part4_curve(eq, theta, dd$grid)
  flags <- c(flat = max(abs(y - y[1])) < 0.01 * abs(y[1]),
             rising = utils::tail(y, 1) > y[1])
  res <- list(cell = cell$cell, equation = eq, design = cell$design, i = i,
              family = cell$family, scale = cell$scale, trials = cell$trials,
              theta = unlist(theta), flags = flags, data = data$response)
  t0 <- proc.time()[["elapsed"]]
  fit <- tryCatch(part5_sbc_bnec(eq, data, pd$prior, dd, seeds[["fit"]], cores),
                  error = function(e) e)
  if (inherits(fit, "error")) {
    res$error <- conditionMessage(fit)
    return(res)
  }
  routes <- list(primary = fit)
  diag <- part2_diagnostics(fit)
  diag$route <- "primary"
  diag$elapsed_s <- proc.time()[["elapsed"]] - t0
  if (part2_fails_p0125(diag)) {
    t1 <- proc.time()[["elapsed"]]
    rf <- tryCatch(part2_refit(fit, seeds[["fit"]], cores), error = function(e) e)
    if (inherits(rf, "error")) {
      res$refit_error <- conditionMessage(rf)
    } else {
      routes$refit <- rf
      d2 <- part2_diagnostics(rf)
      d2$route <- "refit"
      d2$elapsed_s <- proc.time()[["elapsed"]] - t1
      diag <- rbind(diag, d2)
    }
  }
  res$diag <- diag
  scored <- lapply(routes, part5_fit_ranks, eq = eq, theta = theta,
                   seed = seeds[["fit"]], dd = dd)
  res$ranks <- do.call(rbind, lapply(names(scored), function(r) {
    cbind(route = r, scored[[r]]$ranks, stringsAsFactors = FALSE)
  }))
  res$thin <- lapply(scored, `[[`, "thin")
  res$nsec_ref <- vapply(scored, `[[`, numeric(1), "nsec_ref")
  res$nsec_check <- do.call(rbind, lapply(scored, `[[`, "nsec_check"))
  res
}
