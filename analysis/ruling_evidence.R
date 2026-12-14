# Numbers behind notes/divergence-ruling.md: the stored model-average cells of
# Parts 2-4 and the log-axis refit, the SBC cells of Parts 4 and 5 and the
# log-axis refit with their second runs (data/sbc2, without --provisional), and
# the record designs of Part 3.
#
#   Rscript analysis/ruling_evidence.R [--partial | --provisional]
#
# The log-axis cells replace the concentration-axis cells they superseded, and
# Part 5's concentration-axis cells other than R15's design are left out. The
# model-average cells, and the ecxll5 SBC cells, come from the refits in
# data/recfit (`read_stored_cells()`, `read_stored_sbc()`); without them the
# script stops unless `--partial` (pilots only) is given, which skips what
# data/recfit does not cover and leaves the figure unchanged. `--provisional`
# is for the provisional note only (RF, 2026-11-26): it reads the stored
# bd160b83 tables, ecxll5 included, never data/recfit, and leaves out the
# refitted ecxll5 SBC cells and section 10. Every table and the figure are
# given for each prior set. The records are the refits of data/records under
# both prior sets; `--provisional` reads Part 1's fits instead, each under the
# record's own set (data/part3/designs.rds). Errors are medians of log(estimate / truth), printed
# as 100 * (exp - 1). A median is taken as beyond the tested range when
# p_cens >= 0.5.
args <- commandArgs(trailingOnly = TRUE)
partial <- "--partial" %in% args
provisional <- "--provisional" %in% args
if (partial && provisional) {
  stop("--partial and --provisional cannot be combined", call. = FALSE)
}
for (f in c("R/simulate.R", "R/rules.R", "R/part2_average.R", "R/part3_sim.R",
            "R/part4_sim.R", "R/part4_sbc.R", "R/part4_score.R", "R/part5_sbc.R", "R/logaxis.R",
            "R/dense.R", "R/priorset.R", "R/sbc2.R", "R/guard.R", "R/recfit.R")) {
  source(f)
}
banner <- function() {
  if (provisional) cat("PROVISIONAL: bd160b83 values, before the ecxll5 refits of plan section 11\n")
}
banner()
design <- part2_read_design("data/part2/design.rds")
rs <- recfit_scenarios(design)
ids <- rs$scenario[!rs$superseded]
st <- if (provisional) {
  tabs <- lapply(c("data/part3/part3_tables.rds", "data/part4/part4_tables.rds",
                   "data/logaxis/logaxis_tables.rds"), read_collated, design = design)
  pick <- function(part) {
    dplyr::bind_rows(lapply(tabs, function(t) t[[part]][t[[part]]$scenario %in% ids, ]))
  }
  out <- list(scenarios = pick("scenarios"), avg = pick("avg"), eq = pick("eq"))
  if (!setequal(unique(out$avg$scenario), ids) || anyDuplicated(out$scenarios$scenario)) {
    stop("the stored tables do not hold each stored scenario once", call. = FALSE)
  }
  out
} else {
  read_stored_cells(design, ids, partial)
}
have_pipe <- NROW(st$avg) > 0
designs <- readRDS("data/part3/designs.rds")$designs
rec_eq <- if (provisional) {
  dplyr::bind_rows(lapply(sprintf("data/part1/R%02d.rds", 1:51), function(f) readRDS(f)$eq)) |>
    dplyr::inner_join(dplyr::select(designs, anon_id, prior_type), by = "anon_id")
} else {
  readRDS("data/records/records_tables.rds")$eq
}
lower_asymptote <- c("nec4param", "ecx4param", "ecxll4", "ecxll5", "ecxwb1", "ecxwb2")
pct <- function(m) round(100 * (exp(m) - 1))

if (have_pipe) {
  scen <- st$scenarios |>
    dplyr::select(scenario, cell, prior_type, truth_model, truth_ne, truth_ec10, truth_ec50r) |>
    dplyr::mutate(truth = ifelse(truth_model == "nec4param", "T1", "T2"),
                  plateau = !grepl("full", cell))
  eq <- st$eq |>
    dplyr::select(-prior_type) |>
    dplyr::inner_join(scen, by = "scenario")
  avg <- st$avg |>
    dplyr::filter(route == "refit") |>
    dplyr::select(-prior_type) |>
    dplyr::inner_join(scen, by = "scenario") |>
    dplyr::mutate(
      e_ne = log(ifelse(ne_p_cens >= 0.5, Inf, ne_q50) / truth_ne),
      e_ec10 = log(ifelse(ec10_p_cens >= 0.5, Inf, ec10_q50) / truth_ec10),
      e_ec50r = log(ifelse(ec50r_p_cens >= 0.5, Inf, ec50r_q50) / truth_ec50r),
      cov_ec50r = ec50r_q025 <= truth_ec50r & truth_ec50r <= ec50r_q975
    )

  banner()
  cat("1. No divergence screen against the 0.125% rule, after the refit\n")
  avg |>
    dplyr::filter(rule %in% c("none", "p0125")) |>
    dplyr::group_by(prior_type, cell, truth, rule) |>
    dplyr::summarise(weight_removed = round(stats::median(weight_removed), 2),
                     ne = pct(stats::median(e_ne)), ec10 = pct(stats::median(e_ec10)),
                     ec50r = pct(stats::median(e_ec50r)),
                     cov_ec50r = round(mean(cov_ec50r), 2), .groups = "drop") |>
    as.data.frame() |>
    print(row.names = FALSE)

  cat("\n")
  banner()
  cat("2. Divergent transitions after the refit, designs levelling off\n")
  eq |>
    dplyr::filter(route == "refit", plateau, model %in% lower_asymptote) |>
    dplyr::group_by(prior_type, model) |>
    dplyr::summarise(n = dplyr::n(), median_n_div = stats::median(n_div),
                     share_below_100 = round(mean(n_div < 100), 2), .groups = "drop") |>
    as.data.frame() |>
    print(row.names = FALSE)

  cat("\n")
  banner()
  cat("3. Change in the estimates against the weight removed, all rules, after the refit,\n")
  cat("   without the binomial one-observation design\n")
  base <- avg |>
    dplyr::filter(rule == "none") |>
    dplyr::select(scenario, rep, e10_none = e_ec10, e50_none = e_ec50r)
  avg |>
    dplyr::filter(rule != "none", !grepl("binfull", cell)) |>
    dplyr::inner_join(base, by = c("scenario", "rep")) |>
    dplyr::mutate(weight_bin = cut(weight_removed, c(-0.01, 0.5, 0.75, 0.9, 1.01)),
                  d10 = abs(e_ec10 - e10_none), d50 = abs(e_ec50r - e50_none)) |>
    dplyr::group_by(prior_type, weight_bin) |>
    dplyr::summarise(
      n = dplyr::n(),
      median_change_ec10_pct = round(100 * stats::median(d10, na.rm = TRUE), 1),
      median_change_ec50r_pct = round(100 * stats::median(d50, na.rm = TRUE), 1),
      share_change_over_25pct = round(mean(pmax(d10, d50) > log(1.25), na.rm = TRUE), 3),
      ec10_worse_by_10pct = round(mean(abs(e_ec10) > abs(e10_none) + log(1.1)), 2),
      ec50r_worse_by_10pct = round(mean(abs(e_ec50r) > abs(e50_none) + log(1.1)), 2),
      .groups = "drop"
    ) |>
    as.data.frame() |>
    print(row.names = FALSE)

  cat("\n")
  banner()
  cat("4. The 5% limit after the refit against no divergence screen\n")
  avg |>
    dplyr::filter(rule %in% c("none", "p5000")) |>
    dplyr::group_by(prior_type, cell, truth, rule) |>
    dplyr::summarise(weight_removed = round(stats::median(weight_removed), 2),
                     ec10 = pct(stats::median(e_ec10)), ec50r = pct(stats::median(e_ec50r)),
                     cov_ec50r = round(mean(cov_ec50r), 2), .groups = "drop") |>
    tidyr::pivot_wider(names_from = rule, values_from = c(weight_removed, ec10, ec50r, cov_ec50r)) |>
    as.data.frame() |>
    print(row.names = FALSE)
  cat("Share of datasets with nec4param above 5% divergent after the refit:\n")
  eq |>
    dplyr::filter(route == "refit", model == "nec4param") |>
    dplyr::group_by(prior_type, cell) |>
    dplyr::summarise(above_5pct = round(mean(div_ratio > 0.05), 2), .groups = "drop") |>
    as.data.frame() |>
    print(row.names = FALSE)

  cat("\n")
  banner()
  cat("5. Keeping an equation with fewer than 100 divergent transitions if its weight exceeds 0.5\n")
  eq |>
    dplyr::filter(route == "refit") |>
    dplyr::mutate(rescued = !pass_p0125 & pass_none & n_div < 100 & wi_full > 0.5) |>
    dplyr::group_by(prior_type, cell, truth, rep) |>
    dplyr::summarise(rescued = any(rescued), max_weight = max(wi_full), .groups = "drop") |>
    dplyr::group_by(prior_type, cell, truth) |>
    dplyr::summarise(share_rescued = mean(rescued), share_max_weight_over_half = mean(max_weight > 0.5),
                     .groups = "drop") |>
    as.data.frame() |>
    print(row.names = FALSE)
  # Part 1's tables have no pass_ columns; its record weights are in designs.
  dz_all <- if (provisional) {
    dplyr::mutate(designs, own = TRUE)
  } else {
    rec_eq |>
      dplyr::filter(route == "primary") |>
      dplyr::left_join(dplyr::select(designs, anon_id, own_set = prior_type), by = "anon_id") |>
      dplyr::group_by(prior_type, anon_id) |>
      dplyr::summarise(own = own_set[1] == prior_type[1], best_weight = max(wi_full),
                       weight_failing_p0125 = sum(wi_full[!pass_p0125]), .groups = "drop")
  }
  for (pt in sort(unique(dz_all$prior_type))) {
    for (own_only in if (provisional) FALSE else c(FALSE, TRUE)) {
      dz <- dz_all[dz_all$prior_type == pt & (dz_all$own | !own_only), ]
      if (!nrow(dz)) next
      cat("Records,", pt, "set,", if (own_only) "own set only:" else "all:",
          "with an equation above 0.5:", sum(dz$best_weight > 0.5), "of",
          nrow(dz), "; of those, records with at most 0.5 of the weight failing 0.125%:",
          sum(dz$best_weight > 0.5 & dz$weight_failing_p0125 <= 0.5), "\n")
    }
  }

  cat("\n")
  banner()
  cat("6. Weights from the default fit against weights after the refit\n")
  for (pt in sort(unique(eq$prior_type))) {
    e <- eq[eq$prior_type == pt, ]
    w <- e |>
      dplyr::select(scenario, rep, model, route, wi_full) |>
      tidyr::pivot_wider(names_from = route, values_from = wi_full) |>
      dplyr::filter(!is.na(primary), !is.na(refit))
    d <- abs(w$primary - w$refit)
    cat(pt, "set: pairs", nrow(w), "; correlation", round(stats::cor(w$primary, w$refit), 3),
        "; median absolute difference", round(stats::median(d), 4),
        "; 90th percentile", round(stats::quantile(d, 0.9), 3), "\n")
    top <- e |>
      dplyr::group_by(scenario, rep, route) |>
      dplyr::slice_max(wi_full, n = 1, with_ties = FALSE) |>
      dplyr::ungroup() |>
      dplyr::select(scenario, rep, route, model) |>
      tidyr::pivot_wider(names_from = route, values_from = model)
    cat(pt, "set: same top-weighted equation:",
        round(mean(top$primary == top$refit, na.rm = TRUE), 2), "\n")
  }
} else {
  message("No stored cells read from data/recfit: sections 1 to 6 skipped")
}

cat("\n")
banner()
cat("7. Part 5: SBC of the NSEC and of the binomial one-observation design\n")
# Coverage is read from the ranks: with L = 99, a 95% interval contains the
# truth when the rank is 3 to 96, which has probability 0.94 under uniformity,
# and misses it below (rank 0 to 2) or above (97 to 99) with probability 0.03.
x5 <- read_collated("data/part5/part5_tables.rds", design)
x4 <- read_collated("data/part4/part4_tables.rds", design)
la <- read_collated("data/logaxis/logaxis_tables.rds", design)
sbc_designs <- c("R15_r2_p70", "geo_r3_p70_log", "geo_r3_full_log")
sbc <- if (provisional) {
  # Leave out every ecxll5 cell, as --partial does before the refits are collated.
  lapply(c(cells = "sbc_cells", draws = "sbc_draws", diag = "sbc_diag", ranks = "sbc_ranks"),
         function(part) {
           dplyr::bind_rows(lapply(list(x4, la), function(t) {
             d <- t[[part]]
             d[d$design %in% sbc_designs & !grepl("__ecxll5$", d$cell), , drop = FALSE]
           }))
         })
} else {
  read_stored_sbc(design, list(x4, la), sbc_designs, partial)
}
# Ranks with the fit's divergent share and the cell's family, scale and trials;
# Part 4's cells record no family and are Gaussian.
sbc_join <- function(ranks, diag, cells, draws) {
  cells <- dplyr::bind_rows(data.frame(family = character(), scale = character(),
                                       trials = numeric()), cells) |>
    dplyr::mutate(family = dplyr::coalesce(family, "gaussian"))
  ranks |>
    dplyr::inner_join(dplyr::select(cells, cell, family, scale, trials), by = "cell") |>
    dplyr::inner_join(dplyr::select(diag, cell, i, route, div_ratio),
                      by = c("cell", "i", "route")) |>
    dplyr::left_join(dplyr::select(draws, cell, i, step_share), by = c("cell", "i"))
}
keep5 <- x5$sbc_cells$cell[x5$sbc_cells$scale != "conc" | x5$sbc_cells$design == "R15_r2_p70"]
eq5 <- unique(x5$sbc_cells$equation[x5$sbc_cells$family == "gaussian"])
s5 <- sbc_join(x5$sbc_ranks, x5$sbc_diag, x5$sbc_cells, x5$sbc_draws) |>
  dplyr::filter(cell %in% keep5)
s_la <- sbc_join(sbc$ranks, sbc$diag, sbc$cells, sbc$draws)
# The log-axis geometric cells stand in for Part 5's, with Part 5's five equations.
r5 <- dplyr::bind_rows(s5, dplyr::filter(s_la, design %in% c("geo_r3_p70_log", "geo_r3_full_log"),
                                        equation %in% eq5)) |>
  dplyr::mutate(above5 = div_ratio > 0.05, bin = part4_div_bin(div_ratio))
score <- function(d) {
  dplyr::summarise(d, n = dplyr::n(), cov95 = round(mean(rank >= 3 & rank <= 96), 2),
                   below = round(mean(rank <= 2), 3), above = round(mean(rank >= 97), 3),
                   chisq_p = round(part4_chisq_p(rank), 3), .groups = "drop")
}
q4 <- c("ec10", "nec", "nsec", "ec50r")
cat("NSEC, Gaussian designs, five equations pooled: range over divergence bins and routes\n")
r5 |> dplyr::filter(family == "gaussian", quantity == "nsec") |>
  dplyr::group_by(prior_type, route, bin) |> score() |>
  dplyr::group_by(prior_type) |>
  dplyr::summarise(cov95_min = min(cov95), cov95_max = max(cov95), p_min = min(chisq_p, na.rm = TRUE)) |>
  print()
cat("NSEC above 5% divergent, ecx4param, ecxll4 and ecxwb1; all draws, then all draws finite\n")
nsec_ecx <- r5 |>
  dplyr::filter(family == "gaussian", quantity == "nsec", above5,
                equation %in% c("ecx4param", "ecxll4", "ecxwb1"))
nsec_ecx |> dplyr::group_by(prior_type, route) |> score() |> print()
nsec_ecx |> dplyr::filter(p_cens == 0) |> dplyr::group_by(prior_type, route) |> score() |> print()
cat("NSEC by Gaussian design, all bins\n")
r5 |> dplyr::filter(family == "gaussian", quantity == "nsec") |>
  dplyr::mutate(design = sub("__.*", "", cell)) |>
  dplyr::group_by(prior_type, design, route) |> score() |> print()
cat("Binomial, 15 trials: EC10, NEC, NSEC and range EC50, range over bins, routes and quantities\n")
b15 <- r5 |> dplyr::filter(family == "binomial", trials == 15, quantity %in% q4)
b15 |> dplyr::group_by(prior_type, scale, quantity, route, bin) |> score() |>
  dplyr::group_by(prior_type, scale) |>
  dplyr::summarise(cov95_min = min(cov95), cov95_max = max(cov95),
                   tests_below_005 = sum(chisq_p < 0.05, na.rm = TRUE),
                   tests = sum(!is.na(chisq_p)), .groups = "drop") |>
  print()
cat("Binomial, 15 trials, above 5% divergent\n")
b15 |> dplyr::filter(above5) |> dplyr::group_by(prior_type, scale, quantity, route) |> score() |>
  as.data.frame() |> print(row.names = FALSE)
cat("Binomial, 15 trials, log1p scale, ecxll3 above 5%\n")
b15 |> dplyr::filter(scale == "log1p", equation == "ecxll3", above5, quantity != "nec") |>
  dplyr::group_by(prior_type, quantity, route) |> score() |> as.data.frame() |>
  print(row.names = FALSE)
cat("Share of datasets above 5% divergent, default fits, 15 trials\n")
x5$sbc_diag |> dplyr::filter(route == "primary", grepl("t15", cell), cell %in% keep5) |>
  dplyr::group_by(prior_type, cell) |>
  dplyr::summarise(above5 = round(mean(div_ratio > 0.05), 2), .groups = "drop") |>
  as.data.frame() |> print(row.names = FALSE)
cat("Binomial, 60 trials, above 5% divergent\n")
r5 |> dplyr::filter(family == "binomial", trials == 60, above5, quantity %in% c(q4, "beta")) |>
  dplyr::group_by(prior_type, quantity, route) |> score() |> as.data.frame() |>
  print(row.names = FALSE)

cat("\n")
banner()
cat("8. The upper limit of 20% divergent, adopted 2026-11-24\n")
# Bins above 5% are split further here. Part 5 refitted some of Part 4's
# datasets with the same seeds, so each fit is kept once.
r8 <- dplyr::bind_rows(s_la, s5) |>
  dplyr::distinct(cell, i, route, quantity, .keep_all = TRUE) |>
  dplyr::mutate(bin = cut(div_ratio, part4_div_breaks))
cat("SBC, Parts 4 and 5 and the log-axis refit, both routes: EC10, range EC50, NEC and NSEC",
    "by divergent share\n")
r8 |> dplyr::filter(quantity %in% c("ec10", "ec50r", "nec", "nsec")) |>
  dplyr::group_by(prior_type, bin, quantity) |> score() |>
  dplyr::group_by(prior_type, bin) |>
  dplyr::summarise(n = sum(n), cov95_min = min(cov95), cov95_max = max(cov95),
                   below_max = max(below), above_max = max(above), .groups = "drop") |>
  as.data.frame() |> print(row.names = FALSE)
cat("SBC, beta by divergent share\n")
r8 |> dplyr::filter(quantity == "beta") |> dplyr::group_by(prior_type, bin) |> score() |>
  as.data.frame() |> print(row.names = FALSE)

cat("Figure: coverage of each EC estimate by divergent share, notes/figures/coverage_by_share.png\n")
bin_labels <- c("0", "≤0.125%", "0.125–1%", "1–5%", "5–10%",
                "10–20%", "20–40%", ">40%")
est <- c(ec10 = "EC10", ec50r = "EC50", nec = "NEC", nsec = "NSEC")
set_labels <- c(uninformative = "Default prior set", regularizing = "Regularising prior set")
fig_dat <- r8 |>
  dplyr::filter(quantity %in% names(est)) |>
  dplyr::mutate(estimate = factor(est[quantity], levels = est),
                bin = factor(bin, labels = bin_labels),
                prior_set = factor(set_labels[prior_type], levels = set_labels))
cov <- fig_dat |>
  dplyr::group_by(prior_set, estimate, bin) |>
  dplyr::summarise(n = dplyr::n(), k = sum(rank >= 3 & rank <= 96), .groups = "drop") |>
  dplyr::mutate(cov95 = k / n,
                lo = stats::qbeta(0.025, k, n - k + 1),
                hi = stats::qbeta(0.975, k + 1, n - k))
cov |> dplyr::mutate(dplyr::across(c(cov95, lo, hi), \(v) round(v, 3))) |>
  as.data.frame() |> print(row.names = FALSE)
n_bin <- fig_dat |>
  dplyr::distinct(prior_set, cell, i, route, equation, bin) |>
  dplyr::count(prior_set, bin) |>
  dplyr::mutate(shade = ifelse(as.integer(bin) >= 7, "#f0efec", "#fcfcfb"))
ink <- "#52514e"
dodge <- ggplot2::position_dodge(width = 0.6)
fig <- ggplot2::ggplot(cov, ggplot2::aes(bin, cov95, colour = estimate, group = estimate)) +
  ggplot2::annotate("rect", xmin = 6.5, xmax = Inf, ymin = -Inf, ymax = Inf, fill = "#f0efec") +
  ggplot2::geom_hline(yintercept = 0.94, linetype = "dashed", colour = ink, linewidth = 0.4) +
  ggplot2::annotate("text", x = 8.55, y = 0.94, label = "expected\n0.94", hjust = 0,
                    size = 3.2, colour = ink, lineheight = 0.9) +
  # Label the shaded bins in the first panel only, where no interval crosses the label.
  ggplot2::geom_text(data = data.frame(prior_set = factor(set_labels[1], levels = set_labels)),
                     ggplot2::aes(x = 6.6, y = 0.775), label = "dropped under\nthe 20% limit",
                     inherit.aes = FALSE, hjust = 0, vjust = 0, size = 3.2, colour = ink,
                     lineheight = 0.9) +
  ggplot2::geom_linerange(ggplot2::aes(ymin = lo, ymax = hi), position = dodge, linewidth = 0.6) +
  ggplot2::geom_line(position = dodge, linewidth = 0.5, alpha = 0.6) +
  ggplot2::geom_point(ggplot2::aes(shape = estimate), position = dodge, size = 2.4,
                      fill = "#fcfcfb", stroke = 0.9) +
  # The filled label hides an interval that runs to the floor of the panel.
  ggplot2::geom_label(data = n_bin, ggplot2::aes(bin, 0.765, label = paste0(n, " fits"),
                                                 fill = shade),
                      inherit.aes = FALSE, size = 2.8, colour = ink, border.colour = NA,
                      label.padding = ggplot2::unit(0.1, "lines")) +
  ggplot2::scale_fill_identity() +
  ggplot2::facet_wrap(ggplot2::vars(prior_set), ncol = 1) +
  ggplot2::scale_x_discrete() +
  ggplot2::scale_colour_manual(
    values = c(EC10 = "#2a78d6", EC50 = "#eda100", NEC = "#1baf7a", NSEC = "#e34948"), name = NULL) +
  ggplot2::scale_shape_manual(values = c(EC10 = 21, EC50 = 22, NEC = 24, NSEC = 23), name = NULL) +
  # Draw an interval beyond the limits to the edge of the panel instead of dropping it.
  ggplot2::scale_y_continuous(limits = c(0.76, 1), breaks = seq(0.8, 1, 0.05),
                              labels = function(x) paste0(round(100 * x), "%"),
                              oob = function(x, range) pmin(pmax(x, range[1]), range[2])) +
  ggplot2::coord_cartesian(clip = "off") +
  ggplot2::labs(x = "Divergent share of retained draws", y = "Coverage of the 95% interval") +
  ggplot2::theme_minimal(base_size = 11) +
  ggplot2::theme(panel.grid.minor = ggplot2::element_blank(),
                 panel.grid.major.x = ggplot2::element_blank(),
                 panel.grid.major.y = ggplot2::element_line(colour = "#e4e3df", linewidth = 0.3),
                 axis.text = ggplot2::element_text(colour = ink),
                 strip.text = ggplot2::element_text(colour = ink, hjust = 0, size = 11),
                 panel.spacing = ggplot2::unit(1.2, "lines"),
                 legend.position = "top", legend.justification = "left",
                 plot.margin = ggplot2::margin(8, 60, 8, 8),
                 plot.background = ggplot2::element_rect(fill = "#fcfcfb", colour = NA))
if (!partial) {
  dir.create("notes/figures", showWarnings = FALSE)
  ggplot2::ggsave("notes/figures/coverage_by_share.png", fig, width = 8, height = 8.4, dpi = 200)
}

if (have_pipe) {
  cat("Simulated pipelines after the refit: the ruling with and without the 20% limit\n")
  # Where the divergence-only weight exceeds 0.5 the amended ruling drops Rhat or
  # ESS failures and equations above 20%, which is rule p20000; otherwise it is
  # rule p0125. The ruling without the limit is rule none or p0125.
  w_div <- eq |>
    dplyr::filter(route == "refit") |>
    dplyr::group_by(scenario, rep) |>
    dplyr::summarise(w_div_only = sum(wi_full[pass_none & !pass_p0125]), .groups = "drop")
  ruled <- avg |>
    dplyr::inner_join(w_div, by = c("scenario", "rep")) |>
    dplyr::mutate(keep = w_div_only > 0.5)
  both <- dplyr::bind_rows(
    ruled |> dplyr::filter(rule == "none"),
    ruled |> dplyr::filter((keep & rule == "none") | (!keep & rule == "p0125")) |> dplyr::mutate(rule = "ruling"),
    ruled |> dplyr::filter((keep & rule == "p20000") | (!keep & rule == "p0125")) |> dplyr::mutate(rule = "ruling_20pct")
  )
  both |>
    dplyr::group_by(prior_type, cell, truth, rule) |>
    dplyr::summarise(n = dplyr::n(), weight_removed = round(stats::median(weight_removed), 2),
                     ne = pct(stats::median(e_ne)), ec10 = pct(stats::median(e_ec10)),
                     ec50r = pct(stats::median(e_ec50r)), .groups = "drop") |>
    tidyr::pivot_wider(names_from = rule, values_from = c(n, weight_removed, ne, ec10, ec50r)) |>
    as.data.frame() |> print(row.names = FALSE)
} else {
  message("No stored cells read from data/recfit: simulated pipelines skipped")
}

cat("The 51 records after refitting\n")
# `own` marks the record's own prior set, the one the reanalysis fitted.
rec <- rec_eq |>
  dplyr::filter(route == "refit") |>
  dplyr::left_join(dplyr::select(designs, anon_id, own_set = prior_type), by = "anon_id") |>
  dplyr::mutate(own = prior_type == own_set,
                fail_re = (!is.na(max_rhat) & max_rhat > 1.01) | (!is.na(min_ess) & min_ess < 400),
                div_only = !fail_re & div_ratio > 0.00125)
cat("Records and prior sets with an equation failing only on divergences above 40%\n")
old_width <- options(width = 200)
rec |>
  dplyr::filter(div_only, div_ratio > 0.40) |>
  dplyr::group_by(prior_type, own, anon_id) |>
  dplyr::summarise(w_above40 = round(sum(wi_full), 2),
                   eq_above40 = paste(model, collapse = ","), .groups = "drop") |>
  as.data.frame() |> print(row.names = FALSE)
rec |>
  dplyr::group_by(prior_type, own, anon_id) |>
  dplyr::summarise(w_div_only = sum(wi_full[div_only]),
                   w_above20 = sum(wi_full[div_only & div_ratio > 0.20]),
                   w_above40 = sum(wi_full[div_only & div_ratio > 0.40]),
                   max_div_kept = max(c(0, div_ratio[div_only])),
                   eq_above40 = paste(model[div_only & div_ratio > 0.40], collapse = ","),
                   .groups = "drop") |>
  dplyr::filter(w_div_only > 0.5) |>
  dplyr::mutate(dplyr::across(c(w_div_only, w_above20, w_above40, max_div_kept), ~ round(.x, 2))) |>
  as.data.frame() |> print(row.names = FALSE)
options(old_width)

cat("\n")
banner()
cat("9. The 20% limit without the weight test, adopted 2026-11-24\n")
if (have_pipe) {
  # The ruling is rule p20000: Rhat or ESS failures and equations above 20%
  # divergent are dropped, whatever the weights.
  avg_all <- st$avg |>
    dplyr::select(-prior_type) |>
    dplyr::inner_join(scen, by = "scenario") |>
    dplyr::mutate(
      e_ne = log(ifelse(ne_p_cens >= 0.5, Inf, ne_q50) / truth_ne),
      e_ec10 = log(ifelse(ec10_p_cens >= 0.5, Inf, ec10_q50) / truth_ec10),
      e_ec50r = log(ifelse(ec50r_p_cens >= 0.5, Inf, ec50r_q50) / truth_ec50r)
    )
  for (rt in c("refit", "primary")) {
    cat("Route", rt, ": the ruling (p20000) against no divergence screen and the 0.125% rule\n")
    avg_all |>
      dplyr::filter(route == rt, rule %in% c("none", "p0125", "p20000")) |>
      dplyr::group_by(prior_type, cell, truth, rule) |>
      dplyr::summarise(wr = round(stats::median(weight_removed), 2), ne = pct(stats::median(e_ne)),
                       ec10 = pct(stats::median(e_ec10)), ec50r = pct(stats::median(e_ec50r)),
                       .groups = "drop") |>
      tidyr::pivot_wider(names_from = rule, values_from = c(wr, ne, ec10, ec50r)) |>
      dplyr::select(prior_type, cell, truth, wr_p20000, ec10_none, ec10_p20000, ec50r_none,
                    ec50r_p20000, ne_none, ne_p20000, ne_p0125) |>
      as.data.frame() |> print(row.names = FALSE)
  }
  cat("Datasets where the weight test of 2026-11-23 changes the result of the 20% limit, refit route\n")
  diff_w <- ruled |>
    dplyr::filter(!keep, w_div_only > 0, rule %in% c("p0125", "p20000")) |>
    dplyr::select(prior_type, scenario, rep, rule, e_ne, e_ec10, e_ec50r) |>
    tidyr::pivot_wider(names_from = rule, values_from = c(e_ne, e_ec10, e_ec50r))
  for (pt in sort(unique(ruled$prior_type))) {
    cat(pt, "set: n =", sum(diff_w$prior_type == pt), "of",
        sum(ruled$rule == "none" & ruled$prior_type == pt), "\n")
  }
  diff_w |>
    dplyr::group_by(prior_type) |>
    dplyr::summarise(dplyr::across(-c(scenario, rep),
                                   \(v) pct(stats::median(abs(v), na.rm = TRUE)))) |>
    as.data.frame() |> print(row.names = FALSE)
} else {
  message("No stored cells read from data/recfit: section 9 pipelines skipped")
}
cat("Records: equations failing only on divergences kept by the ruling, and the weight test's effect\n")
rec_w <- rec |>
  dplyr::group_by(prior_type, own, anon_id) |>
  dplyr::summarise(w_div_only = sum(wi_full[div_only]),
                   w_le20 = sum(wi_full[div_only & div_ratio <= 0.20]),
                   n_le20 = sum(div_only & div_ratio <= 0.20),
                   n_gt20 = sum(div_only & div_ratio > 0.20), .groups = "drop")
for (pt in sort(unique(rec_w$prior_type))) {
  for (own_only in if (provisional) FALSE else c(FALSE, TRUE)) {
    r <- rec_w[rec_w$prior_type == pt & (rec_w$own | !own_only), ]
    if (!nrow(r)) next
    cat(pt, "set,", if (own_only) "own set only," else "all", "records", nrow(r),
        ": kept by the ruling:", sum(r$n_le20 > 0),
        "; dropped by the weight test:", sum(r$n_le20 > 0 & r$w_div_only <= 0.5),
        "; any above 20%:", sum(r$n_gt20 > 0),
        "; above 20% and kept by the weight test:", sum(r$n_gt20 > 0 & r$w_div_only > 0.5), "\n")
  }
}
rec_w |> dplyr::filter(n_le20 > 0, w_div_only <= 0.5) |>
  dplyr::group_by(prior_type, own) |>
  dplyr::summarise(min = round(min(w_le20), 2), median = round(stats::median(w_le20), 2),
                   max = round(max(w_le20), 2), .groups = "drop") |> print()

if (!provisional) {
  cat("\n10. The SBC of section 8 by the divergent share of a second default-route fit\n")
  # Given the data, the second fit is independent of the first fit's draws, so
  # binning by its share keeps the first fit's ranks uniform (plan section 3).
  # Only the default route has second fits.
  second <- read_collated("data/sbc2/sbc2_tables.rds", design)$diag |>
    dplyr::select(cell, i, div_second = div_ratio)
  qty <- c("ec10", "ec50r", "nec", "nsec", "beta")
  r10 <- r8 |>
    dplyr::filter(route == "primary", quantity %in% qty) |>
    dplyr::left_join(second, by = c("cell", "i"))
  if (anyNA(r10$div_second)) {
    msg <- paste("first fits without a second fit:", sum(is.na(r10$div_second)))
    if (!partial) stop(msg, call. = FALSE)
    message(msg, "; left out")
    r10 <- r10[!is.na(r10$div_second), ]
  }
  # Coverage with Clopper-Pearson intervals, as in the figure.
  by_share <- function(d, share) {
    d |>
      dplyr::mutate(bin = cut(.data[[share]], part4_div_breaks),
                    quantity = factor(quantity, qty)) |>
      dplyr::group_by(prior_type, quantity, bin) |>
      dplyr::summarise(n = dplyr::n(), k = sum(rank >= 3 & rank <= 96),
                       below = round(mean(rank <= 2), 3), above = round(mean(rank >= 97), 3),
                       chisq_p = signif(part4_chisq_p(rank), 2), .groups = "drop") |>
      dplyr::mutate(cov95 = round(k / n, 3), lo = round(stats::qbeta(0.025, k, n - k + 1), 3),
                    hi = round(stats::qbeta(0.975, k + 1, n - k), 3), .before = below) |>
      dplyr::select(-k)
  }
  tab <- dplyr::full_join(by_share(r10, "div_second"), by_share(r10, "div_ratio"),
                          by = c("prior_type", "quantity", "bin"), suffix = c("_2nd", "_own")) |>
    dplyr::arrange(prior_type, quantity, bin)
  options(width = 200)
  for (pt in sort(unique(tab$prior_type))) {
    cat(pt, "set: first fits' ranks by the second fit's share (_2nd) and by their own (_own)\n")
    tab[tab$prior_type == pt, ] |> dplyr::select(-prior_type) |> as.data.frame() |>
      print(row.names = FALSE)
  }
}
