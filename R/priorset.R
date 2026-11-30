# Prior-set variants (priorset): every simulated design is fitted under both
# of bnec()'s prior sets. Each stored cell keeps its results under the set it
# was fitted with, and gains a variant under the other set with the same
# truths, datasets (the stored cell's data seeds through `data_index`), priors
# fixed from the same dataset 0, sampler settings, routes and rules. Only the
# prior set and the fit seeds change. SBC variants are new cells whose truths
# are drawn from the variant's own priors. Builds on R/part3_sim.R,
# R/part3_run.R, R/part5_sbc.R, R/logaxis.R and R/dense.R.

#' The other prior set, and the suffix a variant under it takes
#' @noRd
priorset_other <- function(p) {
  ifelse(p == "regularizing", "uninformative", "regularizing")
}
priorset_suffix <- function(p) ifelse(p == "regularizing", "_reg", "_uninf")

#' Part 2's arm B scenarios in the form of `part3_scenarios()`
#'
#' The datasets of B_T1 and B_T2 are R15's levels with two observations each,
#' which `part3_simulate()` reproduces from the same index.
#' @noRd
priorset_armb <- function(design) {
  b <- part2_scenarios(design)
  b <- b[b$arm == "B", ]
  data.frame(scenario = b$scenario, cell = "R15_r2_p70", truth_model = b$truth_model,
             levels = "R15", n_rep = design$n_rep, plateau = "0.70", group = 0L,
             top = b$top, bot = b$bot, beta = b$beta, nec = b$nec, ec50 = b$ec50,
             sigma = b$sigma, prior_type = design$fit_request$prior_type,
             index = b$index, family = "gaussian", shape = NA_real_, arm = "B",
             trials = NA_integer_, x_fit = "recorded", offset = NA_real_,
             stringsAsFactors = FALSE)
}

#' The stored model-average cells that enter the manuscript, with their scenarios
#'
#' `source` is the scratch directory of the stored outputs and `layout` names
#' their file layout (Part 2's or Part 3's). The order fixes the variants'
#' seed indices: do not reorder.
#' @noRd
priorset_stored <- function(design) {
  conc <- logaxis_conc_scenarios(design)
  la <- logaxis_scenarios(design)
  de <- rbind(dense_scenarios(design), fine_scenarios(design))
  pick <- function(d, cells) {
    do.call(rbind, lapply(cells, function(cl) d[d$cell == cl, names(conc)]))
  }
  out <- rbind(
    priorset_armb(design)[, names(conc)],
    pick(conc, c("R15_r2_full", "R15_r3_p70", "R15_r3_full")),
    pick(la, c("geo_r2_p70_log", "geo_r3_p70_log", "geo_r3_full_log",
               "geo_r3_p70_gam_log")),
    pick(conc, "gamlog_r3_p70"),
    pick(la, c("binfull_r1_full_log", "geo_r3_p70_bin_log")),
    pick(de, c("dense_r3_p70", "dense_r3_full", "fine_r3_p70", "fine_r3_full"))
  )
  out$source <- ifelse(out$cell == "R15_r2_p70", "part2/armB",
                ifelse(out$cell %in% c("R15_r2_full", "R15_r3_p70", "R15_r3_full"), "part3",
                ifelse(out$cell == "gamlog_r3_p70", "part4",
                ifelse(grepl("^(dense|fine)_", out$cell), "dense", "logaxis"))))
  out$layout <- ifelse(out$source == "part2/armB", "part2", "part3")
  rownames(out) <- NULL
  out
}

#' The model-average variants
#'
#' One row per stored scenario, under the other prior set. `index` 501 to 530
#' fixes the fit and weight seeds; `data_index` is the stored scenario's index,
#' which fixes the datasets. `n_datasets` is 100 for R15_r2_p70, as Part 2,
#' and 50 otherwise.
#' @noRd
priorset_scenarios <- function(design) {
  st <- priorset_stored(design)
  out <- st
  out$stored_scenario <- st$scenario
  out$stored_prior_type <- st$prior_type
  out$prior_type <- priorset_other(st$prior_type)
  out$cell <- paste0(st$cell, priorset_suffix(out$prior_type))
  out$scenario <- paste0(ifelse(st$truth_model == "nec4param", "T1_", "T2_"), out$cell)
  out$data_index <- st$index
  out$index <- 500L + seq_len(nrow(st))
  out$n_datasets <- ifelse(st$cell == "R15_r2_p70", 100L, 50L)
  out$group <- 10L
  out$arm <- "V"
  out
}

#' One model-average variant as a list
#' @noRd
priorset_scenario <- function(design, id) {
  sc <- priorset_scenarios(design)
  row <- sc[sc$scenario == id, , drop = FALSE]
  if (nrow(row) != 1L) stop("unknown scenario ", id, call. = FALSE)
  as.list(row)
}

#' The single-equation variants
#'
#' R15's D1 (Part 2's arm A, nine truths, stored regularising) under the
#' default set, then the dense design's nine (stored default) under the
#' regularising set. `index` 541 to 558 fixes the fit seeds; `data_index` the
#' datasets. 100 datasets each.
#' @noRd
priorset_a_scenarios <- function(design) {
  a <- part2_scenarios(design)
  a <- a[a$arm == "A" & a$design == "D1", ]
  d1 <- data.frame(
    scenario = a$scenario, cell = "D1", truth_model = "nec4param", levels = "R15",
    n_rep = design$n_rep, plateau = "0.70", group = 0L, top = a$top, bot = a$bot,
    beta = a$beta, nec = a$nec, ec50 = NA_real_, sigma = a$sigma,
    prior_type = design$fit_request$prior_type, index = a$index, family = "gaussian",
    shape = NA_real_, arm = "A", trials = NA_integer_, x_fit = "recorded",
    offset = NA_real_, pos = a$pos, k = a$k, stringsAsFactors = FALSE
  )
  de <- dense_a_scenarios(design)
  st <- rbind(d1, de[, names(d1)])
  st$source <- ifelse(st$cell == "D1", "part2/armA", "dense")
  st$layout <- ifelse(st$cell == "D1", "part2", "part3")
  out <- st
  out$stored_scenario <- st$scenario
  out$stored_prior_type <- st$prior_type
  out$prior_type <- priorset_other(st$prior_type)
  out$scenario <- paste0(st$scenario, priorset_suffix(out$prior_type))
  out$cell <- paste0(st$cell, priorset_suffix(out$prior_type))
  out$data_index <- st$index
  out$index <- 540L + seq_len(nrow(st))
  out$n_datasets <- 100L
  rownames(out) <- NULL
  out
}

#' One single-equation variant as a list
#' @noRd
priorset_a_scenario <- function(design, id) {
  sc <- priorset_a_scenarios(design)
  row <- sc[sc$scenario == id, , drop = FALSE]
  if (nrow(row) != 1L) stop("unknown scenario ", id, call. = FALSE)
  as.list(row)
}

#' The SBC variants
#'
#' Part 4's seven equations at R15_r2_p70 (stored regularising) under the
#' default set, then at geo_r3_p70_log (stored default) under the regularising
#' set. Truths are drawn from each variant's own priors, so the data and fit
#' seeds are new: `cell_index` 561 to 574 fixes them, as in Part 4. Do not
#' reorder.
#' @noRd
priorset_sbc_cells <- function(design) {
  p4 <- part4_sbc_cells()
  p4 <- p4[p4$design == "R15_r2_p70", ]
  p4$scale <- "conc"
  p4$prior_base <- design$fit_request$prior_type
  la <- logaxis_sbc_cells()
  la <- la[la$design == "geo_r3_p70_log", ]
  la$prior_base <- logaxis_scenario(design, "T1_geo_r3_p70_log")$prior_type
  cols <- c("equation", "design", "cell", "scale", "prior_base")
  g <- rbind(p4[, cols], la[, cols])
  g$base_design <- g$design
  g$base_cell <- g$cell
  g$prior_type <- priorset_other(g$prior_base)
  g$design <- paste0(g$base_design, priorset_suffix(g$prior_type))
  g$cell <- paste(g$design, g$equation, sep = "__")
  g$cell_index <- 560L + seq_len(nrow(g))
  g$family <- "gaussian"
  g$trials <- NA_integer_
  g$prior_base <- NULL
  rownames(g) <- NULL
  g
}

#' Design of an SBC variant: its stored cell's design under the other set
#' @noRd
priorset_sbc_design <- function(design, cell) {
  dd <- if (identical(cell$base_design, "R15_r2_p70")) {
    part5_sbc_design(design, list(family = "gaussian", design = cell$base_design))
  } else {
    logaxis_sbc_design(design, list(design = cell$base_design))
  }
  dd$prior_type <- cell$prior_type
  dd
}

#' Prior set of every scenario defined in the compendium
#'
#' From the scenario definitions of Parts 2 to 4, the log-axis refit, the dense
#' and fine designs and the variants, so that a table stored without the
#' column can be given it when read.
#' @noRd
scenario_prior_types <- function(design) {
  p2 <- part2_scenarios(design)
  rows <- list(
    data.frame(scenario = p2$scenario, prior_type = design$fit_request$prior_type),
    logaxis_conc_scenarios(design)[, c("scenario", "prior_type")],
    logaxis_scenarios(design)[, c("scenario", "prior_type")],
    dense_scenarios(design)[, c("scenario", "prior_type")],
    fine_scenarios(design)[, c("scenario", "prior_type")],
    dense_a_scenarios(design)[, c("scenario", "prior_type")],
    d1r3_scenarios(design)[, c("scenario", "prior_type")],
    priorset_scenarios(design)[, c("scenario", "prior_type")],
    priorset_a_scenarios(design)[, c("scenario", "prior_type")]
  )
  out <- unique(do.call(rbind, rows))
  if (anyDuplicated(out$scenario)) stop("a scenario has two prior sets", call. = FALSE)
  out
}

#' Prior set of every SBC cell defined in the compendium
#'
#' A cell takes the set of the scenario whose dataset 0 fixed its priors:
#' R15_r2_p70 the design's own (regularising), the geometric designs that of
#' their T1 scenario, and the binomial cells of Part 5 the default.
#' @noRd
sbc_cell_prior_types <- function(design) {
  p4 <- part4_sbc_cells()
  p4$prior_type <- vapply(p4$design, function(d) {
    part4_sbc_design(design, d)$prior_type
  }, "")
  p5 <- part5_cells()
  p5 <- p5[p5$family == "binomial", ]
  p5$prior_type <- "uninformative"
  la <- logaxis_sbc_cells()
  la$prior_type <- vapply(la$design, function(d) {
    logaxis_scenario(design, paste0("T1_", d))$prior_type
  }, "")
  dn <- dense_sbc_cells()
  dn$prior_type <- dense_scenario(design, "T1_dense_r3_p70")$prior_type
  ps <- priorset_sbc_cells(design)
  cols <- c("cell", "prior_type")
  out <- unique(rbind(p4[, cols], p5[, cols], la[, cols], dn[, cols], ps[, cols]))
  if (anyDuplicated(out$cell)) stop("an SBC cell has two prior sets", call. = FALSE)
  out
}

#' Add the prior set to every row of a collated list that lacks it
#'
#' A table keyed by `scenario` takes the scenario's set, one keyed by `cell`
#' with SBC cell names the cell's set; tables with neither are left as they
#' are. A row that already has a set keeps it. Stops if a row has neither a
#' set nor a definition, or if its set differs from the definition.
#' @param tables A collated list, as read with `readRDS()`.
#' @noRd
add_prior_type <- function(tables, design) {
  sp <- scenario_prior_types(design)
  cp <- sbc_cell_prior_types(design)
  lapply(tables, function(t) {
    if (!is.data.frame(t)) return(t)
    key <- if ("scenario" %in% names(t)) {
      "scenario"
    } else if ("cell" %in% names(t) && any(t$cell %in% cp$cell)) {
      "cell"
    } else {
      return(t)
    }
    lookup <- if (key == "scenario") sp else cp
    pt <- lookup$prior_type[match(t[[key]], lookup[[key]])]
    if ("prior_type" %in% names(t)) {
      # Keep a stored set where the lookup has none; compare only where both exist.
      old <- t$prior_type
      bad <- !is.na(old) & !is.na(pt) & old != pt
      if (any(bad)) {
        stop("stored prior set differs from its definition for ", key, " ",
             paste(unique(t[[key]][bad]), collapse = ", "), call. = FALSE)
      }
      pt[!is.na(old)] <- old[!is.na(old)]
      if (!anyNA(old)) return(t)
    }
    if (anyNA(pt)) {
      stop("no prior set defined for ", key, " ",
           paste(unique(t[[key]][is.na(pt)]), collapse = ", "), call. = FALSE)
    }
    t$prior_type <- pt
    t
  })
}

#' Read a collated table file, adding the prior set where it is missing
#' @noRd
read_collated <- function(path, design) {
  add_prior_type(readRDS(path), design)
}

#' Output file of a stored dataset, which holds its simulated data
#' @param row A variant's row (or list) with `source`, `layout` and
#'   `stored_scenario`.
#' @noRd
priorset_stored_path <- function(divsens, row, rep) {
  root <- file.path(divsens, row$source)
  if (identical(row$layout, "part2")) {
    part2_paths(root, row$stored_scenario, rep)$sum_primary
  } else {
    part3_paths(root, row$stored_scenario, rep)$out
  }
}

#' Whether a variant's dataset is identical to the stored cell's
#'
#' `NA` where the stored output does not exist.
#' @noRd
priorset_data_match <- function(data, stored_path) {
  if (!file.exists(stored_path)) return(NA)
  d <- readRDS(stored_path)$data
  r <- if (is.data.frame(d)) d$response else d
  identical(as.numeric(r), as.numeric(data$response))
}
