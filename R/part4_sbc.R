# Simulation-based calibration (SBC) of single equations (Part 4).
#
# For each equation and design (a cell), the prior is fixed once, true values
# are drawn from exactly that prior with brms' sample_prior = "only", data are
# simulated from each draw, and the equation is fitted with the same prior. If
# the sampler draws from the posterior, the rank of each true value among the
# posterior draws is uniform, and stays uniform within any stratum defined from
# the data and the sampler's own output (e.g. its divergent share).

#' Equations, designs and the sigma prior of the SBC
#' @noRd
part4_sbc_equations <- c("nec4param", "ecx4param", "ecxll4", "ecxll5", "ecxwb1",
                         "ecxwb2", "ecxexp")
part4_sbc_designs <- c("R15_r2_p70", "geo_r3_p70", "geo_r3_full")

#' Explicit prior on the residual SD
#'
#' Lognormal centred on R15's residual SD (0.044) with a log-scale SD of 0.5,
#' so that the simulated data are in the records' signal-to-noise range. The
#' brms default, student_t(3, 0, 2.5), is set from the response and would give
#' data dominated by noise on this scale.
#' @noRd
part4_sigma_prior <- "lognormal(-3.1236, 0.5)"

#' Posterior draws kept for a rank: L + 1 possible ranks
#' @noRd
part4_sbc_L <- 99L

#' The SBC cells in order of priority
#'
#' Plateau designs first, and within each `nec4param` and `ecx4param` first.
#' `cell_index` fixes the seeds, so do not reorder the rows.
#' @noRd
part4_sbc_cells <- function() {
  g <- expand.grid(equation = part4_sbc_equations, design = part4_sbc_designs,
                   stringsAsFactors = FALSE)
  g$cell <- paste(g$design, g$equation, sep = "__")
  g$cell_index <- seq_len(nrow(g))
  g
}

#' Design of an SBC cell: the T1 scenario whose dataset 0 sets the priors
#' @noRd
part4_sbc_design <- function(design, id) {
  if (identical(id, "R15_r2_p70")) {
    spec <- part2_scenario(design, "B_T1")
    list(spec = spec, prior_type = design$fit_request$prior_type,
         conc = part2_design_conc(design, "D1"),
         d0 = part2_simulate(spec, design, 0))
  } else {
    spec <- part3_scenario(design, paste0("T1_", id))
    list(spec = spec, prior_type = spec$prior_type,
         conc = rep(part3_levels(design, spec$levels), each = spec$n_rep),
         d0 = part3_simulate(spec, design, 0))
  }
}

#' Fixed prior of an SBC cell, with an explicit prior on sigma
#' @noRd
part4_sbc_prior <- function(eq, dd, formula = part2_formula(eq)) {
  p <- suppressMessages(bayesnec::get_priors(formula, data = dd$d0,
                                             family = stats::gaussian(),
                                             prior_type = dd$prior_type))
  p + brms::prior_string(part4_sigma_prior, class = "sigma")
}

#' Fit one equation to one dataset with the cell's fixed prior
#' @noRd
part4_sbc_bnec <- function(eq, data, prior, prior_type, seed, cores = 4, ...) {
  set.seed(seed)
  bayesnec::bnec(part2_formula(eq), data = data, family = stats::gaussian(),
                 prior = prior, prior_type = prior_type, seed = seed,
                 backend = "cmdstanr", cores = cores, refresh = 0, silent = 2, ...)
}

#' Prior draws of a cell, from the same model with sample_prior = "only"
#'
#' Fits the cell's model to dataset 0, then samples it again from the prior
#' alone (4 chains of 2,000 iterations, 1,000 warm-up) and keeps every eighth
#' draw, 500 in all.
#' @return A list of `prior`, `prior_summary` (of the dataset-0 fit), `draws`
#'   (data frame, one row per prior draw), `ess` and `stancode_md5`.
#' @noRd
part4_sbc_prior_draws <- function(eq, dd, seed, cores = 4) {
  prior <- part4_sbc_prior(eq, dd)
  fit0 <- part4_sbc_bnec(eq, dd$d0, prior, dd$prior_type, seed, cores)
  ps <- as.data.frame(brms::prior_summary(fit0$fit))
  # Stan's own initialisation; the dataset-0 inits fit the data, not the prior.
  pf <- stats::update(bayesnec::pull_brmsfit(fit0), sample_prior = "only",
                      chains = 4, iter = 2000, warmup = 1000, seed = seed,
                      init = "random", cores = cores, refresh = 0, silent = 2)
  dr <- as.data.frame(posterior::as_draws_df(pf))
  pars <- c(grep("^b_.*_Intercept$", names(dr), value = TRUE), "sigma")
  keep <- seq(8L, nrow(dr), by = 8L)
  ess <- vapply(pars, function(p) posterior::ess_bulk(
    posterior::extract_variable_matrix(posterior::as_draws_df(pf), p)), numeric(1))
  list(prior = prior, prior_summary = ps, draws = dr[keep, pars, drop = FALSE],
       ess = ess, stancode_md5 = part2_stancode_md5(fit0))
}

#' Mean curve of an equation for a named set of parameter values
#' @noRd
part4_curve <- function(eq, theta, x) {
  f <- get(paste0("pred_", eq), envir = asNamespace("bayesnec"))
  args <- lapply(names(formals(f))[names(formals(f)) != "x"],
                 function(a) theta[[paste0(a, "_Intercept")]])
  names(args) <- names(formals(f))[names(formals(f)) != "x"]
  do.call(f, c(args, list(x = x)))
}

#' Grid on which ecx() reads a curve with the package defaults
#'
#' 500 points from the lowest to the highest tested concentration (0 to 1).
#' @noRd
part4_grid <- function() seq(0, 1, length.out = 500)

#' True EC10 and range EC50 of one parameter draw, by ecx()'s own rule
#'
#' Applies bayesnec's grid search to the true curve on the grid ecx() uses, so
#' that the truth and the posterior draws share one definition. A target the
#' curve does not reach is Inf, and one it has passed before the grid begins
#' is -Inf, as ecx(posterior = TRUE) returns them.
#' @noRd
part4_true_ecx <- function(eq, theta) {
  x <- part4_grid()
  y <- part4_curve(eq, theta, x)
  control <- part4_curve(eq, theta, 0)
  one <- function(val, type) {
    v <- bayesnec:::ecx_from_posterior(matrix(y, nrow = 1), x, val, type,
                                       control, NA_real_)
    below <- isTRUE(attr(v, "below_range")[1])
    v <- as.numeric(v)
    if (is.na(v)) if (below) -Inf else Inf else v
  }
  c(ec10 = one(10, "absolute"), ec50r = one(50, "range"))
}

#' Flags for a parameter draw: a flat curve, or one that rises
#' @noRd
part4_draw_flags <- function(eq, theta) {
  y <- part4_curve(eq, theta, part4_grid())
  c(flat = max(abs(y - y[1])) < 0.01 * abs(y[1]),
    rising = utils::tail(y, 1) > y[1])
}

#' Rank and interval coverage of one true value among posterior draws
#'
#' The rank counts the thinned draws below the truth; ties, which occur for
#' censored values (Inf or -Inf), are broken uniformly at random, which keeps
#' the rank uniform when the sampler is correct. Coverage of the central 50%,
#' 80% and 95% intervals uses all draws, with order-statistic quantiles.
#' @noRd
part4_rank <- function(draws, truth, idx) {
  d <- as.numeric(draws)
  th <- d[idx]
  below <- sum(th < truth)
  ties <- sum(th == truth)
  rank <- below + if (ties > 0) sample.int(ties + 1L, 1L) - 1L else 0L
  cov <- vapply(c(0.5, 0.8, 0.95), function(p) {
    q <- stats::quantile(d, c((1 - p) / 2, 1 - (1 - p) / 2), type = 1,
                         names = FALSE)
    truth >= q[1] && truth <= q[2]
  }, logical(1))
  c(rank = rank, cov50 = cov[1], cov80 = cov[2], cov95 = cov[3])
}

#' Ranks of every parameter, the EC10 and the range EC50 for one fit
#' @noRd
part4_fit_ranks <- function(fit, eq, theta, seed) {
  dr <- as.data.frame(posterior::as_draws_df(fit$fit))
  pars <- names(theta)
  n <- nrow(dr)
  idx <- unique(round(seq(1, n, length.out = part4_sbc_L)))
  q <- function(expr) suppressWarnings(suppressMessages(expr))
  ec10 <- q(bayesnec::ecx(fit, ecx_val = 10, posterior = TRUE))
  ec50r <- q(bayesnec::ecx(fit, ecx_val = 50, type = "range", posterior = TRUE))
  truths <- c(unlist(theta), part4_true_ecx(eq, theta))
  draws <- c(lapply(pars, function(p) dr[[p]]), list(as.numeric(ec10),
                                                     as.numeric(ec50r)))
  names(draws) <- names(truths)
  set.seed(seed)
  out <- do.call(rbind, lapply(names(truths), function(nm) {
    r <- part4_rank(draws[[nm]], truths[[nm]], idx)
    data.frame(quantity = nm, truth = truths[[nm]], rank = r[["rank"]],
               L = length(idx), cov50 = as.logical(r[["cov50"]]),
               cov80 = as.logical(r[["cov80"]]), cov95 = as.logical(r[["cov95"]]),
               p_cens = mean(!is.finite(draws[[nm]])), stringsAsFactors = FALSE)
  }))
  out$quantity <- sub("^b_(.*)_Intercept$", "\\1", out$quantity)
  out
}

#' Seeds of an SBC draw: one for the data, an independent one for the sampler
#' @noRd
part4_sbc_seeds <- function(cell_index, i) {
  c(data = 7e8 + cell_index * 1e4 + i, fit = 8e8 + cell_index * 1e4 + i)
}

#' One SBC draw: simulate, fit, refit where it fails 0.125%, rank both routes
#' @noRd
part4_sbc_one <- function(cell, dd, pd, i, cores = 4) {
  eq <- cell$equation
  theta <- as.list(pd$draws[i, , drop = FALSE])
  seeds <- part4_sbc_seeds(cell$cell_index, i)
  set.seed(seeds[["data"]], kind = "Mersenne-Twister", normal.kind = "Inversion",
           sample.kind = "Rejection")
  mu <- part4_curve(eq, theta, dd$conc)
  data <- data.frame(conc = dd$conc,
                     response = stats::rnorm(length(dd$conc), mu, theta$sigma))
  res <- list(cell = cell$cell, equation = eq, design = cell$design, i = i,
              theta = unlist(theta), flags = part4_draw_flags(eq, theta),
              data = data$response)
  t0 <- proc.time()[["elapsed"]]
  fit <- tryCatch(part4_sbc_bnec(eq, data, pd$prior, dd$prior_type, seeds[["fit"]],
                                 cores), error = function(e) e)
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
  res$ranks <- do.call(rbind, lapply(names(routes), function(r) {
    cbind(route = r, part4_fit_ranks(routes[[r]], eq, theta, seeds[["fit"]]),
          stringsAsFactors = FALSE)
  }))
  res
}
