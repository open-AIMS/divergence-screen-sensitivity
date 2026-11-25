# Second default-route fits of SBC datasets (sbc2).
#
# Each listed dataset is fitted again at the default sampler settings, with the
# first run's fit seed plus 7e8, and ranked as Part 5 ranks. Given the data, the
# second run's sampler is independent of the first run's draws, so the first
# run's ranks can be grouped by the second run's divergent share. Builds on
# R/part4_sbc.R, R/part5_sbc.R, R/logaxis.R and R/dense.R.

#' Added to the first run's fit seed to give the second run's
#' @noRd
sbc2_seed_offset <- 7e8

#' The SBC cells with second runs
#'
#' `source` is the scratch directory of the first run, which holds the cell's
#' prior file and first fits; `n_draws` is the size of the first run. A cell
#' is added by listing it here; `cell_index` stays the first run's, so the
#' data and seeds are the first run's. `base_design` is set for the prior-set
#' variants only. `in_sbc2` is FALSE for the `ecxll5` cells whose first runs
#' were made at bd160b83 (Part 4 and the log-axis refit): their first and
#' second runs both come from the refits of plan section 11, so no task here
#' runs them.
#' @noRd
sbc2_cells <- function(design = part2_read_design()) {
  cols <- c("cell", "equation", "design", "cell_index", "family", "scale", "trials",
            "source", "n_draws", "base_design")
  p4 <- part4_sbc_cells()
  p4 <- p4[p4$design == "R15_r2_p70", ]
  p4$family <- "gaussian"
  p4$scale <- "conc"
  p4$trials <- NA_integer_
  p4$source <- "part4"
  p4$n_draws <- 500L
  p5 <- part5_cells()
  p5 <- p5[p5$family == "binomial" & p5$scale == "log1p", ]
  p5$source <- "part5"
  p5$n_draws <- 300L
  la <- logaxis_sbc_cells()
  la$source <- "logaxis"
  la$n_draws <- 500L
  dn <- dense_sbc_cells()
  dn$source <- "dense"
  dn$n_draws <- 500L
  ps <- priorset_sbc_cells(design)
  ps$source <- "priorset"
  ps$n_draws <- 500L
  p4$base_design <- p5$base_design <- la$base_design <- dn$base_design <- NA_character_
  out <- rbind(p4[, cols], p5[, cols], la[, cols], dn[, cols], ps[, cols])
  cp <- sbc_cell_prior_types(design)
  out$prior_type <- cp$prior_type[match(out$cell, cp$cell)]
  out$in_sbc2 <- !(out$equation == "ecxll5" & out$source %in% c("part4", "logaxis"))
  rownames(out) <- NULL
  out
}

#' Design of a cell, as its first run built it
#' @noRd
sbc2_design <- function(design, cell) {
  switch(cell$source,
    part4 = , part5 = part5_sbc_design(design, cell),
    logaxis = logaxis_sbc_design(design, cell),
    dense = dense_sbc_design(design, cell),
    priorset = priorset_sbc_design(design, cell),
    stop("unknown source ", cell$source, call. = FALSE)
  )
}

#' Paths of a cell's prior file and of the first run's output for draw i
#'
#' @param divsens The compendium's scratch directory, holding one directory
#'   per part.
#' @noRd
sbc2_source_paths <- function(divsens, cell, i) {
  sbc <- file.path(divsens, cell$source, "sbc")
  list(prior = file.path(sbc, "priors", paste0(cell$cell, ".rds")),
       first = file.path(sbc, "out", cell$cell, sprintf("draw_%03d.rds", i)))
}

#' Seeds of the second run of SBC draw i
#' @noRd
sbc2_seeds <- function(cell_index, i) {
  s <- part4_sbc_seeds(cell_index, i)
  c(s, second = s[["fit"]] + sbc2_seed_offset)
}

#' One second run: rebuild the data, fit at the default settings, rank
#'
#' The data are rebuilt from the cell's prior draw and data seed; where the
#' first run's output can be read, `data_match` and `theta_match` record
#' whether they are identical to its own. No refit is made.
#' @return The fields of `part5_sbc_one()` for route `second` only, with the
#'   three seeds.
#' @noRd
sbc2_one <- function(cell, dd, pd, i, first_path = NULL, cores = 4) {
  eq <- cell$equation
  theta <- as.list(pd$draws[i, , drop = FALSE])
  seeds <- sbc2_seeds(cell$cell_index, i)
  data <- part5_sbc_data(eq, theta, dd, seeds[["data"]])
  res <- list(cell = cell$cell, equation = eq, design = cell$design,
              source = cell$source, i = i, seeds = seeds,
              family = cell$family, scale = cell$scale, trials = cell$trials,
              theta = unlist(theta), data = data$response,
              data_match = NA, theta_match = NA)
  if (!is.null(first_path) && file.exists(first_path)) {
    first <- readRDS(first_path)
    res$data_match <- identical(as.numeric(first$data), as.numeric(data$response))
    res$theta_match <- identical(unname(first$theta), unname(unlist(theta)))
    rm(first)
  }
  t0 <- proc.time()[["elapsed"]]
  fit <- tryCatch(part5_sbc_bnec(eq, data, pd$prior, dd, seeds[["second"]], cores),
                  error = function(e) e)
  if (inherits(fit, "error")) {
    res$error <- conditionMessage(fit)
    return(res)
  }
  diag <- part2_diagnostics(fit)
  diag$route <- "second"
  diag$elapsed_s <- proc.time()[["elapsed"]] - t0
  sc <- part5_fit_ranks(fit, eq, theta, seeds[["second"]], dd)
  res$diag <- diag
  res$ranks <- cbind(route = "second", sc$ranks, stringsAsFactors = FALSE)
  res$thin <- list(second = sc$thin)
  res$nsec_ref <- c(second = sc$nsec_ref)
  res$nsec_check <- rbind(second = sc$nsec_check)
  res
}
