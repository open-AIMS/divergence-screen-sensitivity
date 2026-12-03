# Design-derived priors on `beta` (betaprior, plan section 5), under the
# default prior set. Each equation whose `beta` sets the width of its decline
# is given a normal prior on `beta` whose 95% interval keeps that width
# between the smallest gap between tested levels divided by `c` and the tested
# range, at two levels of `c`; every other equation keeps normal(0, 5).
# Pipeline at R15_r2_p70 and geo_r3_p70_log, SBC of four equations at
# geo_r3_p70_log, both with second runs as in R/families.R. Builds on
# R/part3_run.R, R/part5_sbc.R, R/logaxis.R, R/priorset.R, R/sbc2.R and
# R/families.R.

#' The two levels, by the divisor `c` of the smallest gap
#' @noRd
betaprior_levels <- c(strict = 3, moderate = 10)

#' Width constant of each equation whose `beta` sets the width of its decline
#'
#' The concentration interval over which the curve falls from 90% to 10% of
#' its range is `betaprior_width[[eq]] * exp(-beta)` on the fitted axis.
#' `betaprior_width_numeric()` finds the same constants from bayesnec's
#' curves. The width of `ecxll5`, `ecxsigm` and `necsigm` also depends on a
#' second shape parameter, so they have no entry.
#' @noRd
betaprior_wb <- log(log(10)) - log(-log(0.9))
betaprior_width <- c(nec3param = log(9), nec4param = log(9), ecxexp = log(9),
                     ecx4param = log(81), ecxll3 = log(81), ecxll4 = log(81),
                     ecxwb1 = betaprior_wb, ecxwb2 = betaprior_wb,
                     ecxwb1p3 = betaprior_wb, ecxwb2p3 = betaprior_wb)

#' The prior on `beta` that the derived prior replaces
#' @noRd
betaprior_default <- "normal(0, 5)"

#' Width of an equation's decline at `beta` = 0, from bayesnec's curve
#'
#' Finds where `pred_<eq>()` with top 1, bottom 0, `beta` 0 and threshold or
#' EC50 0 crosses 0.9 and 0.1 of its range.
#' @noRd
betaprior_width_numeric <- function(eq) {
  f <- get(paste0("pred_", eq), envir = asNamespace("bayesnec"))
  a <- setdiff(names(formals(f)), "x")
  p <- list(b_top = 1, b_bot = 0, b_beta = 0, b_nec = 0, b_ec50 = 0)[a]
  if (anyNA(names(p))) stop(eq, " has parameters other than top, bot, beta, nec and ec50")
  at <- function(q) {
    stats::uniroot(function(x) do.call(f, c(p, list(x = x))) - q, c(-20, 20),
                   tol = 1e-12)$root
  }
  abs(at(0.1) - at(0.9))
}

#' Smallest gap and range of a scenario's tested levels on its fitted axis
#' @noRd
betaprior_axis <- function(spec, design) {
  lv <- sort(unique(part3_levels(design, spec$levels)))
  x <- if (identical(spec$x_fit, "log1p")) log1p(lv / spec$offset) else lv
  c(gap_min = min(diff(x)), range = diff(range(x)))
}

#' Normal prior on `beta` for width constant `K`
#'
#' Its 95% interval maps onto widths from `log(9) * gap_min / c` to
#' `log(9) * range`, the `nec4param` e-folding band of plan section 5.
#' @return A named vector of `mean` and `sd`.
#' @noRd
betaprior_normal <- function(K, gap_min, range, c) {
  b <- c(log(K / (log(9) * range)), log(K * c / (log(9) * gap_min)))
  c(mean = mean(b), sd = diff(b) / (2 * stats::qnorm(0.975)))
}

#' The derived priors of one design and level
#'
#' @param axis The result of `betaprior_axis()`.
#' @return A data frame with one row per equation of `betaprior_width`: its
#'   constant `K`, the prior's `mean`, `sd` and Stan string (`prior`), and the
#'   widths its 95% interval allows (`w_lo`, `w_hi`).
#' @noRd
betaprior_table <- function(axis, c) {
  n <- t(vapply(betaprior_width, betaprior_normal, numeric(2), gap_min = axis[["gap_min"]],
                range = axis[["range"]], c = c))
  data.frame(equation = names(betaprior_width), K = unname(betaprior_width),
             mean = n[, "mean"], sd = n[, "sd"],
             prior = sprintf("normal(%.15g, %.15g)", n[, "mean"], n[, "sd"]),
             w_lo = log(9) * axis[["gap_min"]] / c, w_hi = log(9) * axis[["range"]],
             gap_min = axis[["gap_min"]], range = axis[["range"]], c = c,
             row.names = NULL, stringsAsFactors = FALSE)
}

#' Replace the prior on `beta` in one equation's fixed prior
#'
#' Stops unless the prior holds exactly one `beta` entry and it is
#' `betaprior_default`.
#' @noRd
betaprior_replace <- function(p, prior, eq = "") {
  k <- which(p$class == "b" & p$nlpar == "beta")
  if (length(k) != 1L || !identical(p$prior[k], betaprior_default)) {
    stop(eq, ": the prior on beta is not one entry of ", betaprior_default, call. = FALSE)
  }
  p$prior[k] <- prior
  p
}

#' The pipeline scenarios of the betaprior analysis
#'
#' T1 and T2 of R15_r2_p70 (its default-set variant, section 10) and of
#' geo_r3_p70_log (stored, default set), at each level of `betaprior_levels`.
#' `index` 361-368 fixes the averaging seeds. Each scenario fits its
#' comparator's datasets (`data_index`) with its comparator's fit seeds
#' (`fit_index`), so that an equation whose prior is unchanged gives the
#' comparator's fit. `source`, `layout` and `stored_scenario` locate the
#' stored dataset. Do not reorder.
#' @noRd
betaprior_scenarios <- function(design) {
  pv <- priorset_scenarios(design)
  la <- logaxis_scenarios(design)
  cols <- names(la)
  r15 <- pv[match(c("T1_R15_r2_p70_uninf", "T2_R15_r2_p70_uninf"), pv$scenario), ]
  geo <- la[match(c("T1_geo_r3_p70_log", "T2_geo_r3_p70_log"), la$scenario), ]
  if (anyNA(r15$scenario) || anyNA(geo$scenario) ||
        !all(c(r15$prior_type, geo$prior_type) == "uninformative")) {
    stop("the comparators are not the default-set cells", call. = FALSE)
  }
  base <- rbind(r15[, cols], geo[, cols])
  base$comparator <- base$scenario
  base$comparator_source <- c("priorset", "priorset", "recfit", "recfit")
  base$data_index <- c(r15$data_index, geo$index)
  base$fit_index <- c(r15$index, geo$index)
  base$source <- c(r15$source, rep("logaxis", 2))
  base$layout <- c(r15$layout, rep("part3", 2))
  base$stored_scenario <- c(r15$stored_scenario, geo$scenario)
  base$base_cell <- c(rep("R15_r2_p70", 2), rep("geo_r3_p70_log", 2))
  out <- do.call(rbind, lapply(names(betaprior_levels), function(lv) {
    s <- base
    s$level <- lv
    s$c <- betaprior_levels[[lv]]
    s$cell <- paste0(s$base_cell, "_", lv)
    s$scenario <- paste0(ifelse(s$truth_model == "nec4param", "T1_", "T2_"), s$cell)
    s
  }))
  out$prior_type <- "uninformative"
  out$index <- 360L + seq_len(nrow(out))
  out$n_datasets <- 50L
  out$group <- 12L
  out$arm <- "P"
  rownames(out) <- NULL
  out
}

#' One betaprior pipeline scenario as a list
#' @noRd
betaprior_scenario <- function(design, id) {
  sc <- betaprior_scenarios(design)
  row <- sc[sc$scenario == id, , drop = FALSE]
  if (nrow(row) != 1L) stop("unknown scenario ", id, call. = FALSE)
  as.list(row)
}

#' Fixed priors of a betaprior scenario
#'
#' The comparator's priors, from the same dataset 0, with the derived prior on
#' `beta` of every equation in `betaprior_width`.
#' @noRd
betaprior_priors <- function(spec, design) {
  p <- part3_priors(spec, design)
  tab <- betaprior_table(betaprior_axis(spec, design), spec$c)
  for (m in intersect(names(p), tab$equation)) {
    p[[m]] <- betaprior_replace(p[[m]], tab$prior[tab$equation == m], m)
  }
  p
}

#' Fixed priors of a betaprior scenario, stored once
#' @noRd
betaprior_scenario_priors <- function(spec, design, root) {
  path <- file.path(root, "priors", paste0(spec$scenario, ".rds"))
  prior <- suppressMessages(betaprior_priors(spec, design))
  if (!file.exists(path)) part2_save(prior, path)
  prior
}

#' Equations of the betaprior SBC cells
#' @noRd
betaprior_sbc_equations <- c("nec4param", "ecx4param", "ecxll4", "ecxwb1")

#' Draws of each betaprior SBC cell
#' @noRd
betaprior_n_draws <- 300L

#' The SBC cells of the betaprior analysis
#'
#' The four equations at geo_r3_p70_log under each level, with truths drawn
#' from the cell's own prior. `cell_index` 369-376 fixes the seeds: do not
#' reorder. `comparator` is the log-axis cell of the same equation under
#' normal(0, 5).
#' @noRd
betaprior_sbc_cells <- function() {
  g <- expand.grid(equation = betaprior_sbc_equations, level = names(betaprior_levels),
                   stringsAsFactors = FALSE)
  g$c <- unname(betaprior_levels[g$level])
  g$design <- paste0("geo_r3_p70_log_", g$level)
  g$cell <- paste(g$design, g$equation, sep = "__")
  g$cell_index <- 368L + seq_len(nrow(g))
  g$family <- "gaussian"
  g$scale <- "log1p"
  g$trials <- NA_integer_
  g$prior_type <- "uninformative"
  g$source <- "betaprior"
  g$n_draws <- betaprior_n_draws
  g$comparator <- paste0("geo_r3_p70_log__", g$equation)
  g[, c("cell", "equation", "design", "level", "c", "cell_index", "family", "scale",
        "trials", "prior_type", "source", "n_draws", "comparator")]
}

#' Design of a betaprior SBC cell, in the form of `logaxis_sbc_design()`
#'
#' `beta_prior` names the derived prior of each equation, which
#' `part5_sbc_prior()` puts in place of normal(0, 5).
#' @noRd
betaprior_sbc_design <- function(design, cell) {
  dd <- logaxis_sbc_design(design, list(design = "geo_r3_p70_log"))
  tab <- betaprior_table(betaprior_axis(dd$spec, design), cell$c)
  dd$beta_prior <- stats::setNames(tab$prior, tab$equation)
  dd
}
