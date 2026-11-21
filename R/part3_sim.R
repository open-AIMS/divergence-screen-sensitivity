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
    # The levels shared by most Gamma records with a plateau.
    gam = c(0, 0.001, 0.01, 0.1, 0.5, 1),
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
  # Group 6: a Gamma response at the design most common among the Gamma
  # records with a plateau, with the median residual CV of their fits.
  gam <- out[out$cell == paste0("R15_", ra, "_p70"), ]
  gam$scenario <- paste0(c("T1_", "T2_"), "gam_r3_p70")
  gam$cell <- "gam_r3_p70"
  gam$levels <- "gam"
  gam$n_rep <- 3L
  gam$group <- 6L
  gam$sigma <- NA_real_
  gam$prior_type <- "uninformative"
  gam$family <- "gamma"
  gam$shape <- part3_gamma_shape
  gam$index <- 200L + 2L * nrow(cells) + 1:2
  out <- rbind(out, gam)
  rownames(out) <- NULL
  out$arm <- "C"
  out
}

#' Gamma shape of group 6: the median over the five Gamma records with a
#' plateau of the shape of their highest-weight equation (residual CV 0.133)
#' @noRd
part3_gamma_shape <- 56.56617

#' Family object of a scenario
#'
#' A variable holding a family object keeps its link in `bnec()`, so the
#' identity link of the records is passed explicitly.
#' @noRd
part3_family <- function(spec) {
  if (identical(spec$family, "gamma")) stats::Gamma(link = "identity") else stats::gaussian()
}

#' One scenario as a list
#' @noRd
part3_scenario <- function(design, id, adequate_rep = 3L) {
  sc <- part3_scenarios(design, adequate_rep)
  row <- sc[sc$scenario == id, , drop = FALSE]
  if (nrow(row) != 1L) stop("unknown scenario ", id, call. = FALSE)
  as.list(row)
}

#' Simulate one dataset of a Part 3 scenario
#' @noRd
part3_simulate <- function(spec, design, rep) {
  conc <- rep(part3_levels(design, spec$levels), each = spec$n_rep)
  set.seed(part2_seed(spec, rep), kind = "Mersenne-Twister",
           normal.kind = "Inversion", sample.kind = "Rejection")
  mu <- part2_mean(conc, spec)
  y <- if (identical(spec$family, "gamma")) {
    stats::rgamma(length(conc), shape = spec$shape, rate = spec$shape / mu)
  } else {
    stats::rnorm(length(conc), mu, spec$sigma)
  }
  data.frame(conc = conc, response = y)
}

#' Fixed priors of a scenario, from dataset 0
#' @noRd
part3_priors <- function(spec, design) {
  d0 <- part3_simulate(spec, design, 0)
  if (identical(spec$family, "gamma")) {
    fam <- part3_family(spec)
    return(bayesnec::get_priors(part2_formula("decline"), data = d0,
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
  bayesnec::bnec(part2_formula("decline"), data = data, family = fam,
                 prior = prior, prior_type = spec$prior_type, seed = seed,
                 backend = "cmdstanr", cores = cores, refresh = 0, silent = 2)
}
