# Part 4 designs run through the Part 3 pipeline: two binomial designs and the
# Gamma records' design fitted on the log1p scale. Rows follow
# part3_scenarios() so that part3_run_rep() fits them unchanged.

#' Normalised offset of the log1p scale of the Gamma design
#'
#' The offset of the two Gamma records with this design, divided by their
#' highest tested concentration and rounded to two significant figures.
#' @noRd
part4_gamma_offset <- 1.6e-4

#' Residual CV of the Gamma design: the mean of the two Gamma records with
#' three observations per concentration (0.048 and 0.061)
#' @noRd
part4_gamma_cv <- 0.0545

#' Trials of the binomial designs
#'
#' The full-decline design takes the trials of the three binomial records
#' sharing its levels; the plateau design takes the median over the 23
#' binomial records (data/part3/designs.rds).
#' @noRd
part4_trials <- c(binfull = 15L, plateau = 60L)

#' Control mean of the binomial truths
#'
#' R15's control mean exceeds 1 in the ecxll4 truth, which a probability
#' cannot. Both binomial truths are R15's curves scaled to a control of 0.95;
#' an absolute ECx is unchanged by the scaling.
#' @noRd
part4_binomial_top <- 0.95

#' Rate of decline on the log1p scale that keeps a truth's EC10
#'
#' Finds `beta` such that the curve on `log1p(conc / offset)`, with the
#' threshold or EC50 at the same concentration as the Gaussian truth, reaches
#' its EC10 at the Gaussian truth's EC10.
#' @param interval Must bracket exactly one root.
#' @noRd
part4_log1p_beta <- function(spec, ec10, interval = c(0, 10)) {
  f <- function(b) {
    s <- spec
    s$beta <- b
    part2_true_ecx(s, 10) - ec10
  }
  stats::uniroot(f, interval, tol = 1e-12)$root
}

#' The scenarios of Part 4's pipeline arm
#' @noRd
part4_scenarios <- function(design) {
  base <- part3_scenarios(design)
  g <- base[base$cell == "geo_r3_p70", ]
  gt <- part2_scenarios(design)
  # Binomial, full decline, at the binomial records' most common geometric
  # design with one observation per concentration.
  b1 <- base[base$cell == "geo_r3_full", ]
  b1$cell <- "binfull_r1_full"
  b1$levels <- "binfull"
  b1$n_rep <- 1L
  # Binomial counterpart of geo_r3_p70.
  b2 <- g
  b2$cell <- "geo_r3_p70_bin"
  bin <- rbind(b1, b2)
  scale <- part4_binomial_top / bin$top
  bin$top <- part4_binomial_top
  bin$bot <- bin$bot * scale
  bin$sigma <- NA_real_
  bin$family <- "binomial"
  bin$shape <- NA_real_
  bin$prior_type <- "uninformative"
  bin$trials <- ifelse(bin$cell == "binfull_r1_full", part4_trials[["binfull"]],
                       part4_trials[["plateau"]])
  # Gamma on log1p(conc / offset), at the Gamma records' design.
  gl <- g
  gl$cell <- "gamlog_r3_p70"
  gl$levels <- "gamlog"
  gl$family <- "gamma"
  gl$shape <- 1 / part4_gamma_cv^2
  gl$sigma <- NA_real_
  gl$prior_type <- "uninformative"
  gl$trials <- NA_integer_
  gl$x_fit <- "log1p"
  gl$offset <- part4_gamma_offset
  gl$nec <- ifelse(is.na(gl$nec), NA_real_, log1p(gl$nec / gl$offset))
  gl$ec50 <- ifelse(is.na(gl$ec50), NA_real_, log1p(gl$ec50 / gl$offset))
  for (i in seq_len(nrow(gl))) {
    target <- part2_true_ecx(as.list(g[i, ]), 10)
    gl$beta[i] <- part4_log1p_beta(as.list(gl[i, ]), target)
  }
  bin$x_fit <- "recorded"
  bin$offset <- NA_real_
  out <- rbind(bin, gl)
  out$scenario <- paste0(ifelse(out$truth_model == "nec4param", "T1_", "T2_"),
                         out$cell)
  out$group <- 7L
  out$arm <- "D"
  out$index <- 217L + seq_len(nrow(out)) - 1L
  rownames(out) <- NULL
  out
}

#' One Part 4 scenario as a list
#' @noRd
part4_scenario <- function(design, id) {
  sc <- part4_scenarios(design)
  row <- sc[sc$scenario == id, , drop = FALSE]
  if (nrow(row) != 1L) stop("unknown scenario ", id, call. = FALSE)
  as.list(row)
}
