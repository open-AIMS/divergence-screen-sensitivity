# Simulation of Part 2: scenarios, true curves, data and true estimates.
#
# Every concentration is on the normalised scale of data/part2/design.rds (the
# motivating record's concentrations divided by its highest tested one).

#' Read the anonymised design of Part 2
#'
#' @param path Path to `design.rds`, written by `part2_build_design()`.
#' @return The design list.
#' @noRd
part2_read_design <- function(path = "data/part2/design.rds") {
  readRDS(path)
}

#' Concentrations of one observation per row for a design
#'
#' `D1` is the motivating record's design. `D2` adds one concentration midway
#' between the two lowest non-zero concentrations, with the same replication.
#'
#' @param design The design list.
#' @param id `"D1"` or `"D2"`.
#' @return A numeric vector, one element per observation, sorted.
#' @noRd
part2_design_conc <- function(design, id) {
  lv <- design$levels
  if (identical(id, "D2")) {
    c12 <- sort(lv[lv > 0])[1:2]
    lv <- sort(c(lv, mean(c12)))
  } else if (!identical(id, "D1")) {
    stop("unknown design ", id, call. = FALSE)
  }
  rep(lv, each = design$n_rep)
}

#' The scenarios of both arms
#'
#' Arm A crosses two designs, three positions of the true `nec` and three
#' steepness values `k`, where `exp(beta) = k / (c2 - c1)`. Arm B uses `D1`
#' with the `nec4param` (`T1`) and `ecxll4` (`T2`) truths. `index` fixes the
#' seeds, so do not reorder the rows.
#'
#' @param design The design list.
#' @return A data frame, one row per scenario.
#' @noRd
part2_scenarios <- function(design) {
  c12 <- sort(design$levels[design$levels > 0])[1:2]
  c1 <- c12[1]
  c2 <- c12[2]
  t1 <- design$truth$nec4param
  t2 <- design$truth$ecxll4
  pos <- c(lo = c1, mid = (c1 + c2) / 2, hi = c1 + 0.9 * (c2 - c1))
  k <- c(1, 3, 10)
  a <- expand.grid(k = k, pos = names(pos), design = c("D1", "D2"),
                   stringsAsFactors = FALSE)
  a <- a[, c("design", "pos", "k")]
  arm_a <- data.frame(
    scenario = sprintf("A_%s_%s_k%02d", a$design, a$pos, a$k),
    arm = "A", design = a$design, truth_model = "nec4param",
    pos = a$pos, k = a$k,
    top = t1[["top"]], bot = t1[["bot"]], beta = log(a$k / (c2 - c1)),
    nec = unname(pos[a$pos]), ec50 = NA_real_, sigma = t1[["sigma"]],
    index = seq_len(nrow(a)), stringsAsFactors = FALSE
  )
  arm_b <- data.frame(
    scenario = c("B_T1", "B_T2"), arm = "B", design = "D1",
    truth_model = c("nec4param", "ecxll4"), pos = NA_character_,
    k = c(exp(t1[["beta"]]) * (c2 - c1), NA_real_),
    top = c(t1[["top"]], t2[["top"]]), bot = c(t1[["bot"]], t2[["bot"]]),
    beta = c(t1[["beta"]], t2[["beta"]]), nec = c(t1[["nec"]], NA_real_),
    ec50 = c(NA_real_, t2[["ec50"]]), sigma = c(t1[["sigma"]], t2[["sigma"]]),
    index = c(101L, 102L), stringsAsFactors = FALSE
  )
  rbind(arm_a, arm_b)
}

#' One scenario as a list
#' @noRd
part2_scenario <- function(design, id) {
  sc <- part2_scenarios(design)
  row <- sc[sc$scenario == id, , drop = FALSE]
  if (nrow(row) != 1L) stop("unknown scenario ", id, call. = FALSE)
  as.list(row)
}

#' True mean response of a scenario
#'
#' Uses the `bayesnec` equations `nec4param` and `ecxll4` (`pred_nec4param()`
#' and `pred_ecxll4()` at commit `bd160b83`).
#'
#' @param x Normalised concentrations.
#' @param spec A scenario list from `part2_scenario()`.
#' @return A numeric vector of means.
#' @noRd
part2_mean <- function(x, spec) {
  # A design fitted on log1p(conc / offset) (Part 4) defines its curve there.
  if (identical(spec$x_fit, "log1p")) x <- log1p(x / spec$offset)
  switch(spec$truth_model,
    nec4param = spec$bot + (spec$top - spec$bot) *
      exp(-exp(spec$beta) * pmax(x - spec$nec, 0)),
    ecxll4 = spec$bot + (spec$top - spec$bot) /
      (1 + exp(exp(spec$beta) * (x - spec$ec50))),
    stop("unknown truth model ", spec$truth_model, call. = FALSE)
  )
}

#' Seed of one replicate
#'
#' Replicate 0 only sets the priors of a scenario; it is never fitted. A
#' scenario with `fit_index` (R/families.R) is fitted with the seeds of the
#' scenario of that index.
#' @noRd
part2_seed <- function(spec, rep) {
  idx <- if (is.null(spec$fit_index) || is.na(spec$fit_index)) spec$index else
    spec$fit_index
  as.integer(idx * 1000L + rep)
}

#' Simulate one replicate dataset
#'
#' Pins every RNG kind, so the data do not depend on the session's defaults.
#'
#' @param spec A scenario list.
#' @param design The design list.
#' @param rep Replicate number, 0 to 100.
#' @return A data frame with `conc` and `response`.
#' @noRd
part2_simulate <- function(spec, design, rep) {
  conc <- part2_design_conc(design, spec$design)
  set.seed(part2_seed(spec, rep), kind = "Mersenne-Twister",
           normal.kind = "Inversion", sample.kind = "Rejection")
  mu <- part2_mean(conc, spec)
  data.frame(conc = conc, response = stats::rnorm(length(conc), mu, spec$sigma))
}

#' True ECx of a scenario under `type = "absolute"`
#'
#' `bayesnec::ecx()` measures from the mean at the control (the lowest tested
#' concentration, here 0) towards 0, and searches only the tested range. A
#' target the true curve does not reach by the highest concentration is `Inf`,
#' as `ecx()` returns a censored draw.
#'
#' @param spec A scenario list.
#' @param ecx_val Percentage, e.g. 10 or 50.
#' @param upper Highest tested concentration (1 on the normalised scale).
#' @return A number.
#' @noRd
part2_true_ecx <- function(spec, ecx_val, upper = 1) {
  control <- part2_mean(0, spec)
  target <- control * (1 - ecx_val / 100)
  f <- function(x) part2_mean(x, spec) - target
  if (f(upper) > 0) return(Inf)
  stats::uniroot(f, c(0, upper), tol = 1e-12)$root
}

#' True estimates of a scenario
#'
#' NEC is the generating `nec` of a `nec4param` truth and undefined otherwise.
#' NSEC has no fixed truth and is not scored.
#'
#' @return A named numeric vector with `ne`, `ec10` and `ec50`.
#' @noRd
part2_truth <- function(spec) {
  ne <- if (identical(spec$truth_model, "nec4param")) spec$nec else NA_real_
  if (identical(spec$x_fit, "log1p")) ne <- spec$offset * expm1(ne)
  c(ne = ne,
    ec10 = part2_true_ecx(spec, 10), ec50 = part2_true_ecx(spec, 50))
}
