# The concentration axis of each simulated design, chosen by the reanalysis's
# rule, and the pipeline scenarios and SBC cells refitted on the log axis.
# Builds on R/part3_sim.R, R/part4_sim.R and R/part5_sbc.R.

#' Axis on which a design is fitted
#'
#' A design is fitted on `log1p(conc / offset)` when it has at least three
#' distinct positive concentrations and the coefficient of variation of the
#' successive gaps between them is lower for `log(conc)` than for `conc`;
#' otherwise against `conc`. The offset is the lowest positive level divided by
#' (the median ratio of successive positive levels - 1), which places the
#' control one typical log step below the lowest treatment.
#'
#' @param levels Concentrations of the design; the control and replicates may
#'   be included. Gaps are taken between positive levels only.
#' @return A list of `axis` (`"log1p"` or `"conc"`), `offset` (`NA` on
#'   `"conc"`), `cv_conc`, `cv_log` and `n_positive`.
#' @noRd
fit_axis <- function(levels) {
  pos <- sort(unique(levels[levels > 0]))
  out <- list(axis = "conc", offset = NA_real_, cv_conc = NA_real_,
              cv_log = NA_real_, n_positive = length(pos))
  if (length(pos) < 3) return(out)
  cv <- function(g) stats::sd(g) / mean(g)
  out$cv_conc <- cv(diff(pos))
  out$cv_log <- cv(diff(log(pos)))
  if (out$cv_log < out$cv_conc) {
    out$axis <- "log1p"
    out$offset <- pos[1] / (stats::median(pos[-1] / pos[-length(pos)]) - 1)
  }
  out
}

#' Levels of every simulated design, by the id used in the scenario tables
#'
#' `D2` is Part 2's arm A design with a level added between the two lowest.
#' @noRd
logaxis_levels <- function(design, id) {
  if (identical(id, "D2")) return(unique(part2_design_conc(design, "D2")))
  part3_levels(design, id)
}

#' Pipeline cells refitted on the log axis, in the order of their seed index
#'
#' The order fixes `index` in `logaxis_scenarios()`: do not reorder.
#' @noRd
logaxis_moved_cells <- c("geo_r3_p70", "geo_r2_p70", "geo_r3_full", "geo_r3_p70_gam",
                         "binfull_r1_full", "geo_r3_p70_bin")

#' The concentration-axis pipeline scenarios of Parts 3 and 4 in one table
#' @noRd
logaxis_conc_scenarios <- function(design) {
  p3 <- part3_scenarios(design)
  p3$trials <- NA_integer_
  p3$x_fit <- "recorded"
  p3$offset <- NA_real_
  p4 <- part4_scenarios(design)
  rbind(p3, p4[, names(p3)])
}

#' Offset used for a design moved to the log axis
#'
#' The rule's offset, except at `binfull`, which takes Part 5's 0.083 so that
#' the pipeline and the SBC cells on that design share one axis.
#' @noRd
logaxis_offset <- function(design, id) {
  if (identical(id, "binfull")) return(part5_binfull_offset)
  fit_axis(logaxis_levels(design, id))$offset
}

#' The steepest log-axis `beta` that keeps a truth's EC10
#'
#' Where an `ecxll4` EC50 lies close to the control on the log axis, a
#' shallow curve that already declines at the control reaches the same EC10,
#' so the EC10 has two roots in `beta`. The steepest keeps the shape of the
#' concentration-axis truth, flat at the control.
#' @noRd
logaxis_beta <- function(spec, ec10) {
  b <- seq(10, -2, by = -0.25)
  f <- vapply(b, function(x) {
    s <- spec
    s$beta <- x
    part2_true_ecx(s, 10) - ec10
  }, numeric(1))
  k <- which(sign(f[-1]) != sign(f[-length(f)]))[1]
  if (is.na(k)) stop("no beta keeps the EC10 of ", spec$scenario, call. = FALSE)
  part4_log1p_beta(spec, ec10, interval = b[c(k + 1L, k)])
}

#' The pipeline scenarios refitted on the log axis
#'
#' One row per truth of each cell in `logaxis_moved_cells`, otherwise as its
#' concentration-axis scenario. The truths follow `gamlog_r3_p70`: the
#' threshold or EC50 at the same concentration, and `beta` chosen so that the
#' EC10 is the concentration-axis truth's (`logaxis_beta()`). Stops if the rule
#' disagrees with the list of moved cells. `index` 223 to 234 fixes the seeds.
#' @noRd
logaxis_scenarios <- function(design) {
  conc <- logaxis_conc_scenarios(design)
  axis <- vapply(conc$levels, function(id) fit_axis(logaxis_levels(design, id))$axis, "")
  rule_moves <- unique(conc$cell[axis == "log1p" & conc$x_fit != "log1p"])
  if (!setequal(rule_moves, logaxis_moved_cells)) {
    stop("the axis rule moves ", paste(sort(rule_moves), collapse = ", "),
         ", not the cells listed in logaxis_moved_cells", call. = FALSE)
  }
  out <- do.call(rbind, lapply(logaxis_moved_cells, function(cl) conc[conc$cell == cl, ]))
  for (i in seq_len(nrow(out))) {
    s <- as.list(out[i, ])
    ec10 <- part2_true_ecx(s, 10)
    s$x_fit <- "log1p"
    s$offset <- logaxis_offset(design, s$levels)
    s$nec <- if (is.na(s$nec)) NA_real_ else log1p(s$nec / s$offset)
    s$ec50 <- if (is.na(s$ec50)) NA_real_ else log1p(s$ec50 / s$offset)
    s$beta <- logaxis_beta(s, ec10)
    out[i, c("x_fit", "offset", "nec", "ec50", "beta")] <- s[c("x_fit", "offset", "nec",
                                                                "ec50", "beta")]
  }
  out$cell <- paste0(out$cell, "_log")
  out$scenario <- paste0(ifelse(out$truth_model == "nec4param", "T1_", "T2_"), out$cell)
  out$group <- 8L
  out$arm <- "L"
  out$index <- 223L + seq_len(nrow(out)) - 1L
  rownames(out) <- NULL
  out
}

#' One log-axis pipeline scenario as a list
#' @noRd
logaxis_scenario <- function(design, id) {
  sc <- logaxis_scenarios(design)
  row <- sc[sc$scenario == id, , drop = FALSE]
  if (nrow(row) != 1L) stop("unknown scenario ", id, call. = FALSE)
  as.list(row)
}

#' The SBC cells refitted on the log axis
#'
#' Part 4's seven equations at its two geometric designs. `cell_index` 201 to
#' 214 fixes the seeds as in Part 4: do not reorder.
#' @noRd
logaxis_sbc_cells <- function() {
  g <- expand.grid(equation = part4_sbc_equations,
                   design = paste0(c("geo_r3_p70", "geo_r3_full"), "_log"),
                   stringsAsFactors = FALSE)
  g$cell <- paste(g$design, g$equation, sep = "__")
  g$cell_index <- 200L + seq_len(nrow(g))
  g$family <- "gaussian"
  g$scale <- "log1p"
  g$trials <- NA_integer_
  g
}

#' Design of a log-axis SBC cell, in the form of `part5_sbc_design()`
#'
#' Dataset 0 of the design's log-axis T1 scenario sets the priors. `xform`
#' returns the estimates to concentration before they are ranked.
#' @noRd
logaxis_sbc_design <- function(design, cell) {
  spec <- logaxis_scenario(design, paste0("T1_", cell$design))
  offset <- spec$offset
  conc <- rep(part3_levels(design, spec$levels), each = spec$n_rep)
  x <- log1p(conc / offset)
  list(spec = spec, prior_type = spec$prior_type, family = "gaussian",
       trials = NA_integer_, log1p = TRUE, offset = offset, conc = conc, x = x,
       grid = seq(min(x), max(x), length.out = 500),
       xform = function(z) offset * expm1(z),
       d0 = part3_simulate(spec, design, 0))
}

#' The axis of every simulated design and where its results are kept
#'
#' One row per pipeline cell, SBC design and Part 2 arm A design: the rule's
#' axis and offset, the offset fitted, the tables holding results on that
#' axis (`results`), and the concentration-axis results they replace.
#' @noRd
logaxis_designs <- function(design) {
  conc <- logaxis_conc_scenarios(design)
  pipe <- unique(conc[, c("cell", "levels", "x_fit", "offset", "arm")])
  rows <- rbind(
    data.frame(study = "Part 2 arm A", cell = c("D1", "D2"), levels = c("R15", "D2"),
               x_fit = "recorded", offset = NA_real_, source = "part2"),
    data.frame(study = "pipeline", cell = "R15_r2_p70", levels = "R15",
               x_fit = "recorded", offset = NA_real_, source = "part3"),
    data.frame(study = "pipeline", pipe[, c("cell", "levels", "x_fit", "offset")],
               source = ifelse(pipe$arm == "D", "part4", "part3")),
    data.frame(study = "SBC", cell = c(part4_sbc_designs, "binfull_t15", "binfull_t60"),
               levels = c("R15", "geo", "geo", "binfull", "binfull"),
               x_fit = "recorded", offset = NA_real_,
               source = c("part4, part5", "part4, part5", "part4, part5", "part5", "part5"))
  )
  ax <- lapply(rows$levels, function(id) fit_axis(logaxis_levels(design, id)))
  rows$levels_shown <- vapply(rows$levels, function(id) {
    paste(signif(sort(logaxis_levels(design, id)), 3), collapse = ", ")
  }, "")
  rows$n_positive <- vapply(ax, `[[`, integer(1), "n_positive")
  rows$cv_conc <- vapply(ax, `[[`, numeric(1), "cv_conc")
  rows$cv_log <- vapply(ax, `[[`, numeric(1), "cv_log")
  rows$axis <- vapply(ax, `[[`, "", "axis")
  rows$offset_rule <- vapply(ax, `[[`, numeric(1), "offset")
  moved <- rows$axis == "log1p" & rows$x_fit != "log1p"
  rows$offset_fitted <- rows$offset
  rows$offset_fitted[moved] <- vapply(rows$levels[moved], function(id) {
    logaxis_offset(design, id)
  }, numeric(1))
  data_dir <- function(src) paste0("data/", gsub(", ", ", data/", src))
  rows$results <- data_dir(rows$source)
  rows$replaces <- NA_character_
  # Binomial SBC cells were fitted on both axes in Part 5; only log1p is kept.
  bin <- rows$study == "SBC" & rows$levels == "binfull"
  rows$results[bin] <- paste0("data/part5 (", rows$cell[bin], "_log1p)")
  rows$replaces[bin] <- paste0("data/part5 (", rows$cell[bin], "_conc)")
  re <- moved & !bin & rows$study != "Part 2 arm A"
  rows$results[re] <- paste0("data/logaxis (", rows$cell[re], "_log)")
  rows$replaces[re] <- data_dir(rows$source[re])
  rows$results[rows$cell == "D2"] <- "not refitted on the log axis"
  rows$offset_fitted[rows$cell == "D2"] <- NA_real_
  rows[, c("study", "cell", "levels", "levels_shown", "n_positive", "cv_conc",
           "cv_log", "axis", "offset_rule", "offset_fitted", "results", "replaces")]
}
