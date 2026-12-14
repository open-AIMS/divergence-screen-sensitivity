# Figures of the article and of notes/results-to-date.md. Each fig_*()
# function returns a ggplot, or a patchwork of ggplots, from the summaries of
# R/results_data.R.

fig_ink <- "#191919"
fig_ink2 <- "#666666"
fig_rules <- c("none", "p20000", "p0125")
fig_rule_cols <- c(none = "#257de0", p20000 = "#00b894", p0125 = "#f47230")
fig_rule_shapes <- c(none = 21, p20000 = 22, p0125 = 24)
fig_div_col <- "#6a4ce2"
fig_set_labels <- c(uninformative = "Default prior set", regularizing = "Regularising prior set")
fig_est_labels <- results_est_labels
fig_pct_lab <- function(x) paste0(x, "%")
fig_rule_lab <- function(x) unname(results_rule_labels[x])

#' At least two labelled breaks inside each panel's range
#' @noRd
fig_breaks3 <- function(lim) {
  b <- pretty(lim, n = 3)
  if (sum(b >= lim[1] & b <= lim[2]) < 2) b <- pretty(lim, n = 5)
  b
}

fig_theme <- ggplot2::theme_minimal(base_size = 11) +
  ggplot2::theme(
    text = ggplot2::element_text(colour = fig_ink),
    axis.text = ggplot2::element_text(colour = fig_ink2),
    axis.title = ggplot2::element_text(colour = fig_ink2),
    strip.text = ggplot2::element_text(colour = fig_ink, hjust = 0),
    strip.text.y = ggplot2::element_text(angle = 0, hjust = 0),
    panel.grid.minor = ggplot2::element_blank(),
    panel.grid.major = ggplot2::element_line(colour = "#e7e7e7", linewidth = 0.3),
    panel.spacing = ggplot2::unit(0.9, "lines"),
    legend.position = "top", legend.justification = "left",
    legend.text = ggplot2::element_text(colour = fig_ink2)
  )

fig_rule_scales <- list(
  ggplot2::scale_fill_manual(values = fig_rule_cols, labels = fig_rule_lab,
                             name = "Divergence limit"),
  ggplot2::scale_shape_manual(values = fig_rule_shapes, labels = fig_rule_lab,
                              name = "Divergence limit")
)

fig_conc_axis <- ggplot2::scale_x_sqrt(breaks = c(0, 0.05, 0.2, 0.5, 1),
                                       labels = c("0", "0.05", "0.2", "0.5", "1"))
fig_conc_lab <- "Concentration (square-root axis)"

#' Bold letters A, B, ... at the top left of panels
#'
#' The text cites a panel by its letter, as in Figure 4B.
#' @param panels A data frame of the facet variables, one row per lettered
#'   panel in reading order, or NULL for a plot without facets.
#' @param start The position in the alphabet of the first letter.
#' @param x The left edge of the panels: 0 on a square-root axis, which turns
#'   -Inf into NaN.
#' @noRd
fig_tag <- function(panels = NULL, start = 1, x = -Inf) {
  if (is.null(panels)) panels <- data.frame(one = 1)
  panels$tag <- LETTERS[start - 1 + seq_len(nrow(panels))]
  panels$x <- x
  ggplot2::geom_text(data = panels, ggplot2::aes(x = x, y = Inf, label = tag),
                     hjust = -0.4, vjust = 1.3, fontface = "bold", size = 3.9,
                     colour = fig_ink, inherit.aes = FALSE)
}

#' Points for the three limits, one row per design, panels by quantity
#'
#' Letters the top panel of each column.
#' @param d Long table with `value`, `rule` and a factor `panel`.
#' @param row The name of the factor column of `d` that sets the rows.
#' @noRd
fig_dot_panels <- function(d, y, row) {
  zero <- data.frame(panel = setdiff(levels(d$panel), levels(d$panel)[1]))
  zero$panel <- factor(zero$panel, levels(d$panel))
  tags <- data.frame(panel = factor(levels(d$panel), levels(d$panel)))
  tags[[row]] <- factor(levels(d[[row]])[1], levels(d[[row]]))
  ggplot2::ggplot(d, ggplot2::aes(value, {{ y }}, fill = rule, shape = rule)) +
    ggplot2::geom_vline(data = zero, ggplot2::aes(xintercept = 0), colour = "#c2c2c2",
                        linewidth = 0.5) +
    ggplot2::geom_point(position = ggplot2::position_dodge(width = 0.7, orientation = "y",
                                                           reverse = TRUE),
                        size = 2.2, stroke = 0.4, colour = "white") +
    fig_tag(tags) +
    fig_rule_scales +
    ggplot2::scale_x_continuous(labels = fig_pct_lab, breaks = fig_breaks3,
                                expand = ggplot2::expansion(mult = c(0.12, 0.05))) +
    ggplot2::scale_y_discrete(limits = rev) +
    ggplot2::facet_grid(rows = ggplot2::vars(.data[[row]]), cols = ggplot2::vars(panel),
                        scales = "free",
                        space = "free_y") +
    ggplot2::labs(x = NULL, y = NULL) +
    fig_theme +
    ggplot2::theme(panel.grid.major.y = ggplot2::element_line(colour = "#f1f1f1"),
                   panel.spacing.x = ggplot2::unit(1.8, "lines"))
}

fig_avg_panels <- c(weight = "Weight removed", ne = "N(S)EC error", ec10 = "EC10 error",
                    ec50r = "EC50 error")

#' Fitted curves and draws of one lower-asymptote equation in a first fit
#' @param e One element of `examples` in data/examples/example_draws.rds.
#' @param truth The true parameter values of the curve that simulated the data.
#' @noRd
fig_example_pair <- function(e, truth, start) {
  gap <- e$levels[e$levels > 0][1:2]
  loc_lab <- c(nec = "nec, the threshold concentration", ec50 = "ec50, the concentration of half the decline")
  curves <- e$curves |> dplyr::arrange(divergent)
  div_scale <- function(legend) {
    ggplot2::scale_colour_manual(
      values = c(`FALSE` = "#b5b5b5", `TRUE` = fig_div_col), labels = c("No", "Yes"),
      name = "Divergent transition",
      guide = if (legend) ggplot2::guide_legend(override.aes = list(size = 2.2, alpha = 1)) else "none"
    )
  }
  p_curve <- ggplot2::ggplot() +
    ggplot2::annotate("rect", xmin = gap[1], xmax = gap[2], ymin = -Inf, ymax = Inf,
                      fill = "#eef4fc") +
    ggplot2::geom_line(data = curves, ggplot2::aes(conc, mean / e$top, group = draw,
                                                   colour = divergent),
                       linewidth = 0.25, alpha = 0.5) +
    ggplot2::geom_line(data = e$truth, ggplot2::aes(conc, mean / e$top), colour = fig_ink,
                       linetype = "11", linewidth = 0.6) +
    ggplot2::geom_point(data = e$data, ggplot2::aes(conc, response / e$top), shape = 21,
                        fill = fig_ink, colour = "white", size = 2, stroke = 0.3) +
    fig_tag(start = start, x = 0) +
    div_scale(FALSE) +
    fig_conc_axis +
    ggplot2::labs(x = fig_conc_lab, y = "Response relative to the true control mean",
                  title = paste0("Fitted curves of ", e$model)) +
    fig_theme
  draws <- e$draws |> dplyr::arrange(divergent)
  p_draws <- ggplot2::ggplot(draws, ggplot2::aes(location, beta)) +
    ggplot2::annotate("rect", xmin = gap[1], xmax = gap[2], ymin = -Inf, ymax = Inf,
                      fill = "#eef4fc") +
    ggplot2::geom_point(ggplot2::aes(colour = divergent, alpha = divergent, size = divergent),
                        stroke = 0) +
    ggplot2::geom_vline(xintercept = truth[[e$location]], colour = fig_ink, linetype = "11",
                        linewidth = 0.5) +
    ggplot2::geom_hline(yintercept = truth[["beta"]], colour = fig_ink, linetype = "11",
                        linewidth = 0.5) +
    fig_tag(start = start + 1) +
    div_scale(start == 1) +
    ggplot2::scale_alpha_manual(values = c(`FALSE` = 0.25, `TRUE` = 0.9), guide = "none") +
    ggplot2::scale_size_manual(values = c(`FALSE` = 0.6, `TRUE` = 1.1), guide = "none") +
    ggplot2::coord_cartesian(xlim = c(0, 0.6)) +
    ggplot2::labs(x = loc_lab[[e$location]], y = "beta, the log of the steepness",
                  title = paste0("Posterior draws of ", e$model)) +
    fig_theme
  list(p_curve, p_draws)
}

#' Two first fits of lower-asymptote equations, with their divergent draws
#'
#' The smooth curve fitted by `ecxll4` (A, B) and the threshold curve fitted by
#' `nec4param` (C, D).
#' @param dr The contents of data/examples/example_draws.rds.
#' @noRd
fig_example_draws <- function(dr, design) {
  ex <- dr$examples
  stopifnot(setequal(names(ex), c("ecxll4", "nec4param")))
  p <- c(fig_example_pair(ex$ecxll4, design$truth$ecxll4, 1),
         fig_example_pair(ex$nec4param, design$truth$nec4param, 3))
  title_theme <- ggplot2::theme(plot.title = ggplot2::element_text(size = 10, colour = fig_ink,
                                                                    hjust = 0))
  p <- lapply(p, function(x) x + title_theme)
  patchwork::wrap_plots(p, ncol = 2)
}

#' The true curves and the first simulated dataset of the threshold curve at 12 designs
#'
#' Responses are divided by the true control mean, and by the trials of a
#' binomial or beta-binomial design. Needs R/families.R and R/dense.R.
#' @noRd
fig_true_curves <- function(design) {
  true_ids <- c("R15_r2_p70_uninf", "R15_r3_p70_reg", "R15_r2_full_uninf", "geo_r3_p70_log_reg",
                "gamlog_r3_p70_reg", "geo_r3_p70_bin_log_reg", "binfull_r1_full_log_reg",
                "dense_r3_p70_reg", "fine_r3_p70_reg", "geo_r3_p70_nb_log_uninf",
                "geo_r3_p70_nb900_log_uninf", "geo_r3_p70_bb_log_uninf")
  spec_for <- function(id) {
    if (grepl("_(nb|nb900|bb)_", id)) families_scenario(design, id) else
      priorset_scenario(design, id)
  }
  panel_of <- function(id) {
    ds <- results_design_of(paste0("T1_", id))
    paste(strwrap(paste0(results_design_labels[[ds]], ", ", tolower(results_decline_of(ds))),
                  30), collapse = "\n")
  }
  grid <- seq(0, 1, length.out = 400)
  truths <- list()
  points <- list()
  declines <- list()
  for (id in true_ids) {
    panel <- panel_of(id)
    for (tr in c("T1", "T2")) {
      s <- spec_for(paste0(tr, "_", id))
      truths[[paste(id, tr)]] <- data.frame(panel = panel, truth = tr, conc = grid,
                                            mean = part2_mean(grid, s) / s$top)
    }
    s <- spec_for(paste0("T1_", id))
    d <- part3_simulate(s, design, 1)
    y <- if (is.null(d$trials)) d$response else d$response / d$trials
    points[[id]] <- data.frame(panel = panel, conc = d$conc, response = y / s$top)
    dc <- dense_decline(s)
    declines[[id]] <- data.frame(panel = panel, lo = dc[["lo"]], hi = dc[["hi"]])
  }
  panels <- vapply(true_ids, panel_of, "")
  stopifnot(!anyDuplicated(panels))
  truths <- dplyr::bind_rows(truths) |>
    dplyr::mutate(panel = factor(panel, panels), truth = factor(truth, c("T1", "T2")))
  points <- dplyr::bind_rows(points) |> dplyr::mutate(panel = factor(panel, panels))
  declines <- dplyr::bind_rows(declines) |> dplyr::mutate(panel = factor(panel, panels))
  ggplot2::ggplot() +
    ggplot2::geom_rect(data = declines, ggplot2::aes(xmin = lo, xmax = hi, ymin = -Inf,
                                                     ymax = Inf),
                       fill = "#eef4fc") +
    ggplot2::geom_line(data = truths, ggplot2::aes(conc, mean, linetype = truth),
                       colour = fig_ink, linewidth = 0.55) +
    ggplot2::geom_point(data = points, ggplot2::aes(conc, response), shape = 21,
                        fill = fig_ink2, colour = "white", size = 1.9, stroke = 0.3) +
    fig_tag(data.frame(panel = factor(panels, panels)), x = 0) +
    ggplot2::scale_linetype_manual(values = c(T1 = "solid", T2 = "22"),
                                   labels = results_curve_labels, name = NULL) +
    fig_conc_axis +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0.05, 0.18))) +
    ggplot2::facet_wrap(ggplot2::vars(panel), ncol = 3, scales = "free_y") +
    ggplot2::labs(x = fig_conc_lab, y = "Response relative to the true control mean") +
    fig_theme
}

#' Divergent share of the first fits of each equation, by design and prior set
#'
#' The six lower-asymptote equations are listed first, above a rule.
#' @param eq The output of `results_equations()`.
#' @param designs The designs, one column each.
#' @noRd
fig_divergent_share <- function(eq, designs = c("R15_r3_p70", "dense_r3_p70", "fine_r3_p70")) {
  bins <- c("None", "Up to 0.125%", "0.125–20%", "20–40%", "Above 40%")
  others <- sort(setdiff(unique(eq$model[eq$design %in% designs]), results_lower))
  d <- eq |>
    dplyr::filter(route == "primary", design %in% designs) |>
    dplyr::mutate(
      bin = cut(div_ratio, c(-Inf, 0, 0.00125, 0.2, 0.4, Inf), labels = bins),
      model = factor(model, c(results_lower, others)),
      design = factor(results_design_labels[design], results_design_labels[designs]),
      set = factor(fig_set_labels[prior_type], fig_set_labels)
    ) |>
    dplyr::count(set, design, model, bin) |>
    dplyr::group_by(set, design, model) |>
    dplyr::mutate(share = n / sum(n)) |>
    dplyr::ungroup()
  stopifnot(all(tapply(d$n, interaction(d$set, d$design, d$model, drop = TRUE), sum) == 100))
  tags <- expand.grid(design = levels(d$design), set = levels(d$set))
  tags <- data.frame(set = factor(tags$set, levels(d$set)),
                     design = factor(tags$design, levels(d$design)))
  ggplot2::ggplot(d, ggplot2::aes(share, model, fill = bin)) +
    ggplot2::geom_col(width = 0.75, colour = "white", linewidth = 0.25,
                      position = ggplot2::position_stack(reverse = TRUE)) +
    ggplot2::geom_hline(yintercept = length(others) + 0.5, colour = fig_ink2, linewidth = 0.4) +
    fig_tag(tags) +
    ggplot2::scale_fill_manual(values = c("#84b9f3", "#519ced", "#2370cd", "#1757ac", "#0e3d7e"),
                               name = "Divergent share") +
    ggplot2::scale_x_continuous(labels = function(x) paste0(100 * x, "%"),
                                breaks = c(0, 0.5, 1),
                                expand = ggplot2::expansion(mult = c(0.12, 0.02))) +
    ggplot2::scale_y_discrete(limits = rev) +
    ggplot2::facet_grid(rows = ggplot2::vars(set), cols = ggplot2::vars(design)) +
    ggplot2::labs(x = "Share of first fits", y = NULL) +
    fig_theme +
    ggplot2::theme(panel.grid.major.y = ggplot2::element_blank())
}

#' Weight removed and errors of each simulated model average, refit route
#'
#' Pooled over designs and prior sets, by the shape of the true decline. Boxes
#' span the quartiles and whiskers the 5th to 95th percentiles.
#' @param avg The output of `results_averages()`.
#' @noRd
fig_average_box <- function(avg) {
  a <- avg[avg$route == "refit" & avg$rule %in% fig_rules, ]
  long <- dplyr::bind_rows(
    dplyr::transmute(a, design, truth, rule, est = "weight", value = 100 * weight_removed),
    dplyr::transmute(a[a$truth == "T1", ], design, truth, rule, est = "ne", value = e_ne),
    dplyr::transmute(a, design, truth, rule, est = "ec10", value = e_ec10),
    dplyr::transmute(a, design, truth, rule, est = "ec50r", value = e_ec50r)
  )
  q <- long |>
    dplyr::mutate(decline = factor(results_decline_of(design),
                                   c("Partial decline", "Complete decline"))) |>
    dplyr::group_by(decline, truth, rule, est) |>
    dplyr::summarise(n = dplyr::n(),
                     y05 = stats::quantile(value, 0.05), y25 = stats::quantile(value, 0.25),
                     y50 = stats::quantile(value, 0.5), y75 = stats::quantile(value, 0.75),
                     y95 = stats::quantile(value, 0.95), .groups = "drop") |>
    dplyr::mutate(rule = factor(rule, fig_rules),
                  truth = factor(results_curve_labels[truth], results_curve_labels))
  stopifnot(all(is.finite(as.matrix(q[, c("y05", "y95")]))))
  box <- function(d, legend) {
    ggplot2::ggplot(d, ggplot2::aes(rule, colour = truth)) +
      ggplot2::geom_boxplot(ggplot2::aes(ymin = y05, lower = y25, middle = y50, upper = y75,
                                         ymax = y95),
                            stat = "identity", width = 0.6, fill = "white",
                            position = ggplot2::position_dodge(width = 0.7)) +
      ggplot2::scale_colour_manual(values = c("Threshold curve" = fig_ink,
                                              "Smooth curve" = "#9a9a9a"), name = NULL,
                                   guide = if (legend) "legend" else "none") +
      ggplot2::scale_x_discrete(labels = function(x) sub(" (", "\n(", fig_rule_lab(x),
                                                         fixed = TRUE)) +
      ggplot2::labs(x = NULL) +
      fig_theme +
      ggplot2::theme(panel.grid.major.x = ggplot2::element_blank())
  }
  declines <- levels(q$decline)
  w <- q[q$est == "weight", ]
  p_w <- box(w, TRUE) +
    fig_tag(data.frame(decline = factor(declines, declines))) +
    ggplot2::scale_y_continuous(labels = fig_pct_lab, limits = c(0, 100),
                                expand = ggplot2::expansion(mult = c(0.02, 0.12))) +
    ggplot2::facet_grid(cols = ggplot2::vars(decline)) +
    ggplot2::labs(y = "Weight removed")
  ests <- c(ne = "N(S)EC", ec10 = "EC10", ec50r = "EC50")
  e <- q[q$est != "weight", ] |>
    dplyr::mutate(est = factor(ests[est], ests))
  tags <- expand.grid(decline = declines, est = ests)
  tags <- data.frame(est = factor(tags$est, ests), decline = factor(tags$decline, declines))
  ratio_breaks <- log(c(0.25, 0.5, 0.8, 1, 1.25, 2, 4))
  p_e <- box(e, FALSE) +
    ggplot2::geom_hline(yintercept = 0, colour = "#c2c2c2", linewidth = 0.4) +
    fig_tag(tags, start = 3) +
    ggplot2::scale_y_continuous(breaks = ratio_breaks,
                                labels = function(b) {
                                  r <- round(100 * (exp(b) - 1))
                                  paste0(ifelse(r > 0, "+", ifelse(r < 0, "−", "")),
                                         abs(r), "%")
                                },
                                expand = ggplot2::expansion(mult = c(0.05, 0.15))) +
    ggplot2::facet_grid(rows = ggplot2::vars(est), cols = ggplot2::vars(decline),
                        scales = "free_y") +
    ggplot2::labs(y = "Error of the estimate (log axis)")
  patchwork::wrap_plots(p_w, p_e, ncol = 1, heights = c(1, 3))
}

#' The model average by design under the three limits, refit route
#' @param cells The output of `results_cells()`.
#' @param tr The true curve, "T1" or "T2".
#' @noRd
fig_average <- function(cells, tr) {
  avg <- cells[cells$route == "refit" & cells$rule %in% fig_rules, ]
  stopifnot(all(avg$n %in% c(50, 100)), all(is.finite(avg$ec10)), all(is.finite(avg$ec50r)))
  keep <- if (tr == "T1") names(fig_avg_panels) else setdiff(names(fig_avg_panels), "ne")
  lab_order <- unique(results_design_labels[c(results_p70, results_full)])
  d <- avg[avg$truth == tr, ] |>
    tidyr::pivot_longer(dplyr::all_of(keep), names_to = "panel") |>
    dplyr::mutate(
      panel = factor(fig_avg_panels[panel], fig_avg_panels[keep]),
      rule = factor(rule, fig_rules),
      block = paste0(fig_set_labels[prior_type], ",\n", tolower(results_decline_of(design))),
      block = factor(block, unique(block[order(prior_type != "uninformative",
                                               !design %in% results_p70)])),
      design = factor(results_design_labels[design], lab_order)
    )
  fig_dot_panels(d, design, "block")
}

#' Pseudo-BMA and stacking weights, refit route
#' @param stk The output of `results_stacking()`.
#' @noRd
fig_stacking <- function(stk) {
  d <- stk |>
    dplyr::filter(rule %in% fig_rules, route == "refit") |>
    dplyr::select(cell, truth, rule, method, weight, ne, ec10, ec50r) |>
    tidyr::pivot_longer(c(weight, ne, ec10, ec50r), names_to = "panel") |>
    dplyr::filter(!is.na(value)) |>
    dplyr::mutate(panel = factor(fig_avg_panels[panel], fig_avg_panels),
                  rule = factor(rule, fig_rules),
                  method = factor(ifelse(method == "stacking", "Stacking", "Pseudo-BMA"),
                                  c("Pseudo-BMA", "Stacking")),
                  cell = paste0(results_design_labels[cell],
                                ifelse(cell == "R15_r2_p70", ",\nregularising set",
                                       ",\ndefault set"), ",\n",
                                tolower(results_curve_labels[truth])))
  d$cell <- factor(d$cell, unique(d$cell))
  fig_dot_panels(d, method, "cell")
}

#' Coverage of the 95% interval of the first SBC runs, binned by the second
#' run's divergent share
#' @param dat Ranks from `results_sbc()`.
#' @param ... Further grouping columns.
#' @param quantities The quantities, named by their column value, labelled by
#'   their value.
#' @noRd
fig_coverage <- function(dat, ..., quantities = c(ec10 = "EC10", ec50r = "EC50")) {
  bin_labels <- c("0", "≤0.125%", "0.125–1%", "1–5%", "5–10%", "10–20%", "20–40%", ">40%")
  dat |>
    dplyr::filter(route == "primary", quantity %in% names(quantities)) |>
    dplyr::mutate(bin = factor(cut(div_second, part4_div_breaks), labels = bin_labels),
                  estimate = factor(quantities[quantity], quantities)) |>
    results_coverage(..., estimate, bin)
}

fig_cov_layers <- function(ylim) {
  list(
    ggplot2::annotate("rect", xmin = 6.5, xmax = Inf, ymin = -Inf, ymax = Inf, fill = "#f4f4f4"),
    ggplot2::geom_hline(yintercept = 94, linetype = "dashed", colour = fig_ink2, linewidth = 0.4),
    ggplot2::scale_y_continuous(labels = fig_pct_lab, limits = ylim,
                                oob = function(x, range) pmin(pmax(x, range[1]), range[2])),
    ggplot2::labs(x = "Divergent share of the second fit of the dataset",
                  y = "Coverage of the 95% interval"),
    fig_theme,
    ggplot2::theme(panel.grid.major.x = ggplot2::element_blank(),
                   axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
  )
}

#' SBC coverage of the EC10, EC50, NSEC and `beta` by the second run's
#' divergent share, all cells of each prior set pooled
#' @param pr The output of `results_sbc()`.
#' @noRd
fig_sbc_by_share <- function(pr) {
  q <- c(ec10 = "EC10", ec50r = "EC50", nsec = "NSEC", beta = "beta")
  d <- pr |>
    dplyr::mutate(set = factor(fig_set_labels[prior_type], fig_set_labels)) |>
    fig_coverage(set, quantities = q)
  tags <- expand.grid(estimate = q, set = fig_set_labels)
  tags <- data.frame(set = factor(tags$set, fig_set_labels), estimate = factor(tags$estimate, q))
  ggplot2::ggplot(d, ggplot2::aes(bin, cov, group = 1)) +
    fig_cov_layers(c(50, 101)) +
    ggplot2::geom_linerange(ggplot2::aes(ymin = lo, ymax = hi), colour = "#84b9f3",
                            linewidth = 0.9) +
    ggplot2::geom_line(colour = "#257de0", linewidth = 0.4) +
    ggplot2::geom_point(colour = "#257de0", size = 1.8) +
    ggplot2::geom_text(ggplot2::aes(y = 52, label = n), size = 2.1, colour = fig_ink2,
                       angle = 90, hjust = 0) +
    fig_tag(tags) +
    ggplot2::facet_grid(rows = ggplot2::vars(set), cols = ggplot2::vars(estimate))
}

#' SBC coverage in the negative binomial and beta-binomial cells, `ecxexp`
#' against the six lower-asymptote equations
#' @param fx The output of `results_sbc(families = TRUE)`.
#' @noRd
fig_sbc_families <- function(fx) {
  fx$equations <- factor(ifelse(fx$equation == "ecxexp", "ecxexp",
                                "Six lower-asymptote equations"),
                         c("ecxexp", "Six lower-asymptote equations"))
  blocks <- c("Negative binomial,\ndefault prior set", "Negative binomial,\nregularising prior set",
              "Beta-binomial,\ndefault prior set", "Beta-binomial,\nregularising prior set")
  fx$block <- factor(paste0(c(negbinomial = "Negative binomial",
                              beta_binomial = "Beta-binomial")[fx$family],
                            ",\n", tolower(fig_set_labels[fx$prior_type])), blocks)
  d <- fig_coverage(fx, block, equations)
  tags <- expand.grid(estimate = c("EC10", "EC50"), block = blocks)
  tags <- data.frame(block = factor(tags$block, blocks),
                     estimate = factor(tags$estimate, c("EC10", "EC50")))
  ggplot2::ggplot(d, ggplot2::aes(bin, cov, colour = equations, shape = equations,
                                  group = equations)) +
    fig_cov_layers(c(0, 100)) +
    ggplot2::geom_linerange(ggplot2::aes(ymin = lo, ymax = hi), linewidth = 0.6,
                            position = ggplot2::position_dodge(width = 0.5)) +
    ggplot2::geom_line(linewidth = 0.4, position = ggplot2::position_dodge(width = 0.5)) +
    ggplot2::geom_point(size = 1.9, fill = "white", stroke = 0.7,
                        position = ggplot2::position_dodge(width = 0.5)) +
    fig_tag(tags) +
    ggplot2::scale_colour_manual(values = c(fig_div_col, fig_ink2), name = NULL) +
    ggplot2::scale_shape_manual(values = c(21, 22), name = NULL) +
    ggplot2::facet_grid(rows = ggplot2::vars(block), cols = ggplot2::vars(estimate))
}

#' The model average under the derived priors on `beta`, threshold curve,
#' first fits only
#' @param bp The output of `results_betaprior()`.
#' @noRd
fig_betaprior <- function(bp) {
  d <- bp |>
    dplyr::filter(truth == "T1", route == "primary", rule %in% fig_rules) |>
    dplyr::group_by(design, prior, rule) |>
    dplyr::summarise(n = dplyr::n(), weight = 100 * stats::median(weight_removed),
                     ne = results_pct(stats::median(e_ne)),
                     ec10 = results_pct(stats::median(e_ec10)),
                     ec50r = results_pct(stats::median(e_ec50r)), .groups = "drop") |>
    tidyr::pivot_longer(c(weight, ne, ec10, ec50r), names_to = "panel") |>
    dplyr::mutate(panel = factor(fig_avg_panels[panel], fig_avg_panels),
                  rule = factor(rule, fig_rules),
                  prior = factor(prior, c("normal(0, 5)", "moderate", "strict")),
                  design = factor(results_design_labels[design],
                                  results_design_labels[c("R15_r2_p70", "geo_r3_p70_log")]))
  stopifnot(all(d$n == 50), !anyNA(d$prior), !anyNA(d$design))
  fig_dot_panels(d, prior, "design")
}

#' The records under their own prior set, refit route
#' @param rec The output of `results_records()`.
#' @noRd
fig_records <- function(rec) {
  fam_labels <- c(binomial = "Binomial", gaussian = "Gaussian", gamma = "Gamma",
                  beta_binomial = "Beta-binomial", negbinomial = "Negative binomial")
  r <- rec[rec$route == "refit" & rec$rule %in% fig_rules, ]
  stopifnot(nrow(r) == 3 * 51, all(r$status == "ok"))
  none <- dplyr::select(r[r$rule == "none", ], anon_id, ne0 = ne_q50, ec100 = ec10_q50,
                        ec50r0 = ec50r_q50)
  order_ids <- r[r$rule == "p0125", ] |> dplyr::arrange(weight_removed) |> dplyr::pull(anon_id)
  panels <- c("Weight removed", "Change in N(S)EC", "Change in EC10", "Change in EC50")
  d <- r |>
    dplyr::inner_join(none, by = "anon_id") |>
    dplyr::mutate(weight = 100 * weight_removed,
                  ne = ifelse(rule == "none", NA, 100 * (ne_q50 / ne0 - 1)),
                  ec10 = ifelse(rule == "none", NA, 100 * (ec10_q50 / ec100 - 1)),
                  ec50r = ifelse(rule == "none", NA, 100 * (ec50r_q50 / ec50r0 - 1))) |>
    dplyr::select(anon_id, family, rule, weight, ne, ec10, ec50r) |>
    tidyr::pivot_longer(c(weight, ne, ec10, ec50r), names_to = "panel") |>
    dplyr::filter(!is.na(value)) |>
    dplyr::mutate(
      panel = factor(stats::setNames(panels, c("weight", "ne", "ec10", "ec50r"))[panel], panels),
      rule = factor(rule, fig_rules), family = factor(fam_labels[family], fam_labels),
      anon_id = factor(anon_id, rev(order_ids))
    )
  stopifnot(!anyNA(d$family))
  tens <- expand.grid(panel = factor(panels[-1], panels), x = c(-10, 10))
  fig_dot_panels(d, anon_id, "family") +
    ggplot2::geom_vline(data = tens, ggplot2::aes(xintercept = x), linetype = "dotted",
                        colour = fig_ink2)
}

fig_route_labels <- c(refit = "With the refit", primary = "Without the refit")
fig_limit_axis <- c(results_limits[-length(results_limits)], none = "No\nlimit")
fig_lim_marks <- ggplot2::geom_vline(xintercept = match(c("0.125", "20"), fig_limit_axis),
                                     colour = "#e3e3e3", linewidth = 2.5)

#' Four measures against the divergence limit
#' @param cells The output of `results_cells()`.
#' @param by_limit The output of `results_by_limit()`.
#' @param rec The output of `results_records()`.
#' @noRd
fig_limits_summary <- function(cells, by_limit, rec) {
  lims <- fig_limit_axis
  sim <- dplyr::mutate(by_limit, series = fig_est_labels[est])
  rec_changed <- results_records_changed(rec) |>
    dplyr::group_by(route, est, rule) |>
    dplyr::summarise(value = 100 * mean(changed), .groups = "drop") |>
    dplyr::mutate(series = fig_est_labels[est])
  weights <- dplyr::bind_rows(
    cells |>
      dplyr::group_by(route, rule) |>
      dplyr::summarise(value = stats::median(weight), .groups = "drop") |>
      dplyr::mutate(series = "Simulated designs"),
    rec |>
      dplyr::group_by(route, rule) |>
      dplyr::summarise(value = 100 * stats::median(weight_removed), .groups = "drop") |>
      dplyr::mutate(series = "Records")
  )
  panels <- c("Simulated datasets with an estimate\noff by more than 25%",
              "Simulated datasets whose 95%\ninterval contains the truth",
              "Records whose estimate changed\nby more than 10%",
              "Median weight removed")
  lim_lv <- function(d, panel) {
    dplyr::mutate(d, rule = factor(lims[as.character(rule)], lims),
                  panel = factor(panel, panels))
  }
  lines <- dplyr::bind_rows(lim_lv(dplyr::mutate(sim, value = off), panels[1]),
                            lim_lv(dplyr::mutate(sim, value = covered), panels[2]),
                            lim_lv(rec_changed, panels[3]), lim_lv(weights, panels[4])) |>
    dplyr::mutate(route = factor(fig_route_labels[route], fig_route_labels))
  stopifnot(!anyNA(lines$rule))
  series_cols <- c("N(S)EC" = "#6a4ce2", "EC10" = "#d1438b", "EC50" = "#8a5a00",
                   "Simulated designs" = fig_ink, "Records" = "#9a9a9a")
  ggplot2::ggplot() +
    fig_lim_marks +
    ggplot2::geom_line(data = lines, ggplot2::aes(rule, value, colour = series, linetype = route,
                                                  group = interaction(series, route)),
                       linewidth = 0.7) +
    ggplot2::geom_point(data = lines, ggplot2::aes(rule, value, colour = series), size = 1.4) +
    fig_tag(data.frame(panel = factor(panels, panels))) +
    ggplot2::scale_colour_manual(values = series_cols, breaks = names(series_cols), name = NULL,
                                 guide = ggplot2::guide_legend(order = 2)) +
    ggplot2::scale_linetype_manual(values = c("solid", "22"), name = NULL,
                                   guide = ggplot2::guide_legend(order = 1)) +
    ggplot2::scale_y_continuous(labels = fig_pct_lab,
                                expand = ggplot2::expansion(mult = c(0.05, 0.15))) +
    ggplot2::facet_wrap(ggplot2::vars(panel), ncol = 2, scales = "free_y") +
    ggplot2::labs(x = "Divergence limit (% of draws)", y = NULL) +
    fig_theme +
    ggplot2::theme(legend.box = "vertical",
                   axis.text.x = ggplot2::element_text(size = 7.5))
}

#' Estimates drawn above the curves, one line per limit
#'
#' `base` is the lowest y of the lines.
#' @noRd
fig_strip_y <- function(base, i, step = 0.07) base + step * (i - 1)

#' Fits of each equation and of the model averages to one dataset in each of
#' four scenarios, refit route
#' @param ex The contents of data/examples/example_fits.rds.
#' @noRd
fig_fits_average <- function(ex) {
  avg_rows <- c(T1_R15_r2_p70_uninf = "Threshold curve, uneven,\n2 replicates, partial decline,\ndefault set",
                T2_R15_r2_p70_uninf = "Smooth curve, uneven,\n2 replicates, partial decline,\ndefault set",
                T1_geo_r3_p70_log_reg = "Threshold curve, geometric,\n3 replicates, partial decline,\nregularising set",
                T1_R15_r2_full_uninf = "Threshold curve, uneven,\n2 replicates, complete decline,\ndefault set")
  stopifnot(setequal(names(ex$averages), names(avg_rows)))
  verdicts <- c("Passes both limits", "Removed by the 0.125% limit only", "Removed by both limits")
  cols <- c("Equations" = "Each equation", "Average" = "Model average")
  eq_lines <- list()
  avg_lines <- list()
  avg_data <- list()
  est_lines <- list()
  est_truth <- list()
  est_labels <- list()
  for (sc in names(avg_rows)) {
    a <- ex$averages[[sc]]
    row <- avg_rows[[sc]]
    top <- a$truth$mean[1]
    v <- a$eq |>
      dplyr::mutate(verdict = dplyr::case_when(pass_p0125 ~ verdicts[1],
                                               pass_p20000 ~ verdicts[2],
                                               TRUE ~ verdicts[3]))
    eq_lines[[sc]] <- a$eq_curves |>
      dplyr::inner_join(dplyr::select(v, model, verdict), by = "model") |>
      dplyr::mutate(row = row, panel = cols[["Equations"]], q50 = q50 / top)
    avg_lines[[sc]] <- a$avg |>
      dplyr::mutate(row = row, panel = cols[["Average"]],
                    dplyr::across(c(q50, q025, q975), ~ .x / top))
    avg_data[[sc]] <- dplyr::bind_rows(
      lapply(cols, function(p) {
        dplyr::bind_rows(data.frame(kind = "data", conc = a$data$conc, y = a$data$response / top),
                         data.frame(kind = "truth", conc = a$truth$conc, y = a$truth$mean / top)) |>
          dplyr::mutate(row = row, panel = p)
      })
    )
    base <- max(c(a$data$response, a$avg$q975, a$truth$mean) / top) + 0.08
    est <- a$estimates |>
      dplyr::mutate(rule = factor(rule, fig_rules), i = as.integer(rule))
    qty <- if (startsWith(sc, "T2")) "ec50r" else c("ne", "ec50r")
    for (k in seq_along(qty)) {
      q <- qty[k]
      y0 <- base + (k - 1) * 4 * 0.07
      est_lines[[paste(sc, q)]] <- data.frame(
        row = row, panel = cols[["Average"]], rule = est$rule,
        x = est[[paste0(q, "_q50")]], lo = est[[paste0(q, "_q025")]],
        hi = est[[paste0(q, "_q975")]], y = fig_strip_y(y0, est$i)
      )
      est_truth[[paste(sc, q)]] <- data.frame(
        row = row, panel = cols[["Average"]], x = a$truth_est[[q]],
        y = fig_strip_y(y0, 1) - 0.03, yend = fig_strip_y(y0, 3) + 0.03
      )
      est_labels[[paste(sc, q)]] <- data.frame(
        row = row, panel = cols[["Average"]], y = fig_strip_y(y0, 2),
        label = c(ne = "N(S)EC", ec50r = "EC50")[[q]]
      )
    }
  }
  rows_lv <- unname(avg_rows)
  lv <- function(d) dplyr::mutate(d, row = factor(row, rows_lv), panel = factor(panel, cols))
  eq_lines <- lv(dplyr::bind_rows(eq_lines)) |> dplyr::mutate(verdict = factor(verdict, verdicts))
  avg_lines <- lv(dplyr::bind_rows(avg_lines)) |> dplyr::mutate(rule = factor(rule, fig_rules))
  avg_data <- lv(dplyr::bind_rows(avg_data))
  est_lines <- lv(dplyr::bind_rows(est_lines))
  est_truth <- lv(dplyr::bind_rows(est_truth))
  est_labels <- lv(dplyr::bind_rows(est_labels))
  tags <- expand.grid(panel = cols, row = rows_lv)
  tags <- data.frame(row = factor(tags$row, rows_lv), panel = factor(tags$panel, cols))
  verdict_cols <- c("#9a9a9a", fig_div_col, fig_div_col)
  verdict_lty <- c("solid", "solid", "42")
  fig <- ggplot2::ggplot()
  # Draw each verdict as its own layer, so that its colour stays out of the limit scale.
  for (i in seq_along(verdicts)) {
    fig <- fig + ggplot2::geom_line(data = eq_lines[eq_lines$verdict == verdicts[i], ],
                                    ggplot2::aes(conc, q50, group = model, linetype = verdict),
                                    colour = verdict_cols[i], linewidth = 0.5)
  }
  fig +
    ggplot2::geom_ribbon(data = avg_lines, ggplot2::aes(conc, ymin = q025, ymax = q975,
                                                        fill = rule),
                         alpha = 0.12) +
    ggplot2::geom_line(data = avg_lines[avg_lines$rule == "none", ],
                       ggplot2::aes(conc, q50, colour = rule), linewidth = 1.5) +
    ggplot2::geom_line(data = avg_lines[avg_lines$rule != "none", ],
                       ggplot2::aes(conc, q50, colour = rule), linewidth = 0.6) +
    ggplot2::geom_line(data = avg_data[avg_data$kind == "truth", ], ggplot2::aes(conc, y),
                       colour = fig_ink, linetype = "11", linewidth = 0.55) +
    ggplot2::geom_point(data = avg_data[avg_data$kind == "data", ], ggplot2::aes(conc, y),
                        shape = 21, fill = fig_ink2, colour = "white", size = 1.7,
                        stroke = 0.3) +
    ggplot2::geom_segment(data = est_truth, ggplot2::aes(x = x, xend = x, y = y, yend = yend),
                          colour = fig_ink, linewidth = 0.5) +
    ggplot2::geom_linerange(data = est_lines, ggplot2::aes(xmin = lo, xmax = hi, y = y,
                                                           colour = rule), linewidth = 0.5) +
    ggplot2::geom_point(data = est_lines, ggplot2::aes(x, y, fill = rule, shape = rule),
                        colour = "white", size = 2, stroke = 0.3) +
    ggplot2::geom_text(data = est_labels, ggplot2::aes(x = 0.03, y = y, label = label), hjust = 0,
                       size = 2.7, colour = fig_ink2) +
    fig_tag(tags, x = 0) +
    ggplot2::scale_linetype_manual(
      values = verdict_lty, name = "Equation",
      guide = ggplot2::guide_legend(order = 2, ncol = 1,
                                    override.aes = list(colour = verdict_cols))
    ) +
    ggplot2::scale_colour_manual(values = fig_rule_cols, labels = fig_rule_lab,
                                 name = "Model average, divergence limit",
                                 guide = ggplot2::guide_legend(order = 1)) +
    ggplot2::scale_fill_manual(values = fig_rule_cols, labels = fig_rule_lab,
                               name = "Model average, divergence limit",
                               guide = ggplot2::guide_legend(order = 1)) +
    ggplot2::scale_shape_manual(values = fig_rule_shapes, labels = fig_rule_lab,
                                name = "Model average, divergence limit",
                                guide = ggplot2::guide_legend(order = 1)) +
    ggplot2::scale_y_continuous(breaks = function(lim) {
      b <- pretty(c(lim[1], 1), 5)
      b[b <= 1.05]
    }) +
    fig_conc_axis +
    ggplot2::facet_grid(rows = ggplot2::vars(row), cols = ggplot2::vars(panel),
                        scales = "free_y") +
    ggplot2::labs(x = fig_conc_lab, y = "Response relative to the true control mean") +
    fig_theme +
    ggplot2::theme(legend.box = "horizontal", legend.box.just = "top")
}

# The figures below are used only by notes/results-to-date.md.


fig_positions <- c(lo = "Start", mid = "Middle", hi = "0.9 across")

#' Median NEC error of `nec4param` fitted alone, first fits
#' @param a The output of `results_single()`.
#' @noRd
fig_single_equation <- function(a) {
  d <- a |>
    dplyr::filter(stage == "primary") |>
    dplyr::mutate(position = factor(fig_positions[position], fig_positions),
                  k = factor(k, c(1, 3, 10)),
                  design = factor(design, c("D1", "D1_r3", "dense")),
                  prior_set = factor(fig_set_labels[prior_type], fig_set_labels)) |>
    dplyr::group_by(design, prior_set, position, k) |>
    dplyr::summarise(n = dplyr::n(), ne = results_pct(stats::median(e_ne)), .groups = "drop")
  stopifnot(all(d$n == 100))
  ggplot2::ggplot(d, ggplot2::aes(position, ne, colour = k, group = k, shape = k)) +
    ggplot2::geom_hline(yintercept = 0, colour = "#c2c2c2", linewidth = 0.5) +
    ggplot2::geom_line(linewidth = 0.6) +
    ggplot2::geom_point(size = 2.2, fill = "white", stroke = 0.8) +
    ggplot2::scale_colour_manual(values = c("1" = "#84b9f3", "3" = "#2370cd", "10" = "#0e3d7e"),
                                 name = "Steepness k") +
    ggplot2::scale_shape_manual(values = c("1" = 21, "3" = 24, "10" = 22), name = "Steepness k") +
    ggplot2::scale_y_continuous(labels = fig_pct_lab) +
    ggplot2::facet_grid(rows = ggplot2::vars(prior_set), cols = ggplot2::vars(design)) +
    ggplot2::labs(x = "Position of the true threshold in the gap", y = "NEC error") +
    fig_theme
}

#' One median at every design against the limit, refit route
#' @param cells The output of `results_cells()`.
#' @param v The column of `cells`: "weight", "ne", "ec10" or "ec50r".
#' @noRd
fig_limits_by_design <- function(cells, v, ylab, truths = c("T1", "T2")) {
  d <- cells |>
    dplyr::filter(route == "refit", truth %in% truths) |>
    dplyr::mutate(value = .data[[v]], rule = factor(results_limits[rule], results_limits),
                  design = factor(design, c(results_p70, results_full)),
                  prior_set = factor(fig_set_labels[prior_type], fig_set_labels))
  stopifnot(all(is.finite(d$value)))
  ggplot2::ggplot(d, ggplot2::aes(rule, value, colour = prior_set, linetype = truth,
                                  group = interaction(prior_set, truth))) +
    fig_lim_marks +
    ggplot2::geom_hline(yintercept = 0, colour = "#c2c2c2", linewidth = 0.4) +
    ggplot2::geom_line(linewidth = 0.55) +
    ggplot2::geom_point(size = 0.9) +
    ggplot2::scale_colour_manual(values = c(fig_ink, "#9a9a9a"), name = NULL,
                                 guide = ggplot2::guide_legend(order = 1)) +
    ggplot2::scale_linetype_manual(values = c(T1 = "solid", T2 = "22"), name = "True curve",
                                   guide = ggplot2::guide_legend(order = 2)) +
    ggplot2::facet_wrap(ggplot2::vars(design), ncol = 4, scales = "free_y") +
    ggplot2::labs(x = "Divergence limit (% of draws)", y = ylab) +
    fig_theme +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 90, hjust = 1, vjust = 0.5,
                                                       size = 7),
                   strip.text = ggplot2::element_text(size = 8.5))
}

#' The example fits of `nec4param` alone at D1, laid out by position and k
#' @return A list of `curve`, `truth`, `pts`, `nec` and `draws`.
#' @noRd
fig_single_examples <- function(ex) {
  pos_labels <- c(lo = "Start of the gap", mid = "Middle", hi = "0.9 across")
  sg <- ex$singles
  stopifnot(length(sg) == 6)
  lab <- function(s) {
    data.frame(position = factor(pos_labels[[s$pos]], pos_labels),
               k = factor(paste0("k = ", s$k), c("k = 3", "k = 10")))
  }
  list(
    curve = dplyr::bind_rows(lapply(sg, function(s) cbind(lab(s), s$curve))),
    truth = dplyr::bind_rows(lapply(sg, function(s) cbind(lab(s), s$truth))),
    pts = dplyr::bind_rows(lapply(sg, function(s) cbind(lab(s), s$data))),
    nec = dplyr::bind_rows(lapply(sg, function(s) {
      cbind(lab(s), x = s$nec[["q50"]], lo = s$nec[["q025"]], hi = s$nec[["q975"]],
            truth = s$truth_nec, rep = s$rep)
    })),
    draws = dplyr::bind_rows(lapply(sg, function(s) cbind(lab(s), s$draws))) |>
      dplyr::arrange(divergent)
  )
}

#' Fits of `nec4param` alone to one dataset of D1 for each position and k
#' @noRd
fig_fits_single <- function(ex, design) {
  gap <- sort(design$levels[design$levels > 0])[1:2]
  s <- fig_single_examples(ex)
  y_nec <- max(s$pts$response, s$curve$q975) + 0.06
  ggplot2::ggplot() +
    ggplot2::annotate("rect", xmin = gap[1], xmax = gap[2], ymin = -Inf, ymax = Inf,
                      fill = "#eef4fc") +
    ggplot2::geom_ribbon(data = s$curve, ggplot2::aes(conc, ymin = q025, ymax = q975),
                         fill = "#257de0", alpha = 0.15) +
    ggplot2::geom_line(data = s$curve, ggplot2::aes(conc, q50, colour = "Fitted nec4param"),
                       linewidth = 0.7) +
    ggplot2::geom_line(data = s$truth, ggplot2::aes(conc, mean, colour = "True curve"),
                       linetype = "11", linewidth = 0.55) +
    ggplot2::geom_point(data = s$pts, ggplot2::aes(conc, response), shape = 21, fill = fig_ink2,
                        colour = "white", size = 1.8, stroke = 0.3) +
    ggplot2::geom_segment(data = s$nec, ggplot2::aes(x = truth, xend = truth, y = y_nec - 0.03,
                                                     yend = y_nec + 0.03), colour = fig_ink,
                          linewidth = 0.5) +
    ggplot2::geom_linerange(data = s$nec, ggplot2::aes(xmin = lo, xmax = hi, y = y_nec),
                            colour = "#257de0", linewidth = 0.5) +
    ggplot2::geom_point(data = s$nec, ggplot2::aes(x, y_nec), shape = 21, fill = "#257de0",
                        colour = "white", size = 2.1, stroke = 0.3) +
    ggplot2::annotate("text", x = 0, y = y_nec, label = "NEC", hjust = 0, size = 2.7,
                      colour = fig_ink2) +
    ggplot2::scale_colour_manual(values = c("Fitted nec4param" = "#257de0", "True curve" = fig_ink),
                                 name = NULL,
                                 guide = ggplot2::guide_legend(
                                   override.aes = list(linetype = c("solid", "11"))
                                 )) +
    ggplot2::scale_y_continuous(breaks = c(0.6, 0.8, 1)) +
    fig_conc_axis +
    ggplot2::facet_grid(rows = ggplot2::vars(k), cols = ggplot2::vars(position)) +
    ggplot2::labs(x = fig_conc_lab, y = "Response") +
    fig_theme
}

#' The `nec` and `beta` draws of the fits of `fig_fits_single()`
#' @noRd
fig_fits_draws <- function(ex, design) {
  gap <- sort(design$levels[design$levels > 0])[1:2]
  s <- fig_single_examples(ex)
  ggplot2::ggplot(s$draws, ggplot2::aes(nec, beta)) +
    ggplot2::annotate("rect", xmin = gap[1], xmax = gap[2], ymin = -Inf, ymax = Inf,
                      fill = "#eef4fc") +
    ggplot2::geom_point(ggplot2::aes(colour = divergent, size = divergent, alpha = divergent),
                        stroke = 0) +
    ggplot2::geom_vline(data = s$nec, ggplot2::aes(xintercept = truth), colour = fig_ink,
                        linetype = "11", linewidth = 0.5) +
    ggplot2::scale_colour_manual(values = c(`FALSE` = "#9a9a9a", `TRUE` = "#6a4ce2"),
                                 labels = c("No", "Yes"), name = "Divergent transition") +
    ggplot2::scale_size_manual(values = c(`FALSE` = 0.5, `TRUE` = 1.1), guide = "none") +
    ggplot2::scale_alpha_manual(values = c(`FALSE` = 0.25, `TRUE` = 0.9), guide = "none") +
    ggplot2::guides(colour = ggplot2::guide_legend(override.aes = list(size = 2, alpha = 1))) +
    ggplot2::coord_cartesian(xlim = c(0, 0.7)) +
    ggplot2::facet_grid(rows = ggplot2::vars(k), cols = ggplot2::vars(position)) +
    ggplot2::labs(x = "nec (concentration)", y = "beta (log of the steepness)") +
    fig_theme
}
