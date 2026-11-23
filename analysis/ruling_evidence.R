# Numbers behind notes/divergence-ruling.md, from the collated tables of Parts
# 3 and 4 and the record designs of Part 3.
#
#   Rscript analysis/ruling_evidence.R
#
# Errors are medians of log(estimate / truth), printed as 100 * (exp - 1). A
# median is taken as beyond the tested range when p_cens >= 0.5.

x3 <- readRDS("data/part3/part3_tables.rds")
x4 <- readRDS("data/part4/part4_tables.rds")
designs <- readRDS("data/part3/designs.rds")$designs
lower_asymptote <- c("nec4param", "ecx4param", "ecxll4", "ecxll5", "ecxwb1", "ecxwb2")
pct <- function(m) round(100 * (exp(m) - 1))

scen <- dplyr::bind_rows(x3$scenarios, x4$scenarios) |>
  dplyr::select(scenario, cell, truth_model, truth_ne, truth_ec10, truth_ec50r) |>
  dplyr::mutate(truth = ifelse(truth_model == "nec4param", "T1", "T2"),
                plateau = !grepl("full", cell))
eq <- dplyr::bind_rows(x3$eq, x4$eq) |>
  dplyr::inner_join(scen, by = "scenario")
avg <- dplyr::bind_rows(x3$avg, x4$avg) |>
  dplyr::filter(route == "refit") |>
  dplyr::inner_join(scen, by = "scenario") |>
  dplyr::mutate(
    e_ne = log(ifelse(ne_p_cens >= 0.5, Inf, ne_q50) / truth_ne),
    e_ec10 = log(ifelse(ec10_p_cens >= 0.5, Inf, ec10_q50) / truth_ec10),
    e_ec50r = log(ifelse(ec50r_p_cens >= 0.5, Inf, ec50r_q50) / truth_ec50r),
    cov_ec50r = ec50r_q025 <= truth_ec50r & truth_ec50r <= ec50r_q975
  )

cat("1. No divergence screen against the 0.125% rule, after the refit\n")
avg |>
  dplyr::filter(rule %in% c("none", "p0125")) |>
  dplyr::group_by(cell, truth, rule) |>
  dplyr::summarise(weight_removed = round(stats::median(weight_removed), 2),
                   ne = pct(stats::median(e_ne)), ec10 = pct(stats::median(e_ec10)),
                   ec50r = pct(stats::median(e_ec50r)),
                   cov_ec50r = round(mean(cov_ec50r), 2), .groups = "drop") |>
  as.data.frame() |>
  print(row.names = FALSE)

cat("\n2. Divergent transitions after the refit, designs levelling off\n")
eq |>
  dplyr::filter(route == "refit", plateau, model %in% lower_asymptote) |>
  dplyr::group_by(model) |>
  dplyr::summarise(n = dplyr::n(), median_n_div = stats::median(n_div),
                   share_below_100 = round(mean(n_div < 100), 2), .groups = "drop") |>
  as.data.frame() |>
  print(row.names = FALSE)

cat("\n3. Change in the estimates against the weight removed, all rules, after the refit,\n")
cat("   without the binomial one-observation design\n")
base <- avg |>
  dplyr::filter(rule == "none") |>
  dplyr::select(scenario, rep, e10_none = e_ec10, e50_none = e_ec50r)
avg |>
  dplyr::filter(rule != "none", !grepl("binfull", cell)) |>
  dplyr::inner_join(base, by = c("scenario", "rep")) |>
  dplyr::mutate(weight_bin = cut(weight_removed, c(-0.01, 0.5, 0.75, 0.9, 1.01)),
                d10 = abs(e_ec10 - e10_none), d50 = abs(e_ec50r - e50_none)) |>
  dplyr::group_by(weight_bin) |>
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

cat("\n4. The 5% limit after the refit against no divergence screen\n")
avg |>
  dplyr::filter(rule %in% c("none", "p5000")) |>
  dplyr::group_by(cell, truth, rule) |>
  dplyr::summarise(weight_removed = round(stats::median(weight_removed), 2),
                   ec10 = pct(stats::median(e_ec10)), ec50r = pct(stats::median(e_ec50r)),
                   cov_ec50r = round(mean(cov_ec50r), 2), .groups = "drop") |>
  tidyr::pivot_wider(names_from = rule, values_from = c(weight_removed, ec10, ec50r, cov_ec50r)) |>
  as.data.frame() |>
  print(row.names = FALSE)
cat("Share of datasets with nec4param above 5% divergent after the refit:\n")
eq |>
  dplyr::filter(route == "refit", model == "nec4param") |>
  dplyr::group_by(cell) |>
  dplyr::summarise(above_5pct = round(mean(div_ratio > 0.05), 2), .groups = "drop") |>
  as.data.frame() |>
  print(row.names = FALSE)

cat("\n5. Keeping an equation with fewer than 100 divergent transitions if its weight exceeds 0.5\n")
eq |>
  dplyr::filter(route == "refit") |>
  dplyr::mutate(rescued = !pass_p0125 & pass_none & n_div < 100 & wi_full > 0.5) |>
  dplyr::group_by(cell, truth, rep) |>
  dplyr::summarise(rescued = any(rescued), max_weight = max(wi_full), .groups = "drop") |>
  dplyr::group_by(cell, truth) |>
  dplyr::summarise(share_rescued = mean(rescued), share_max_weight_over_half = mean(max_weight > 0.5),
                   .groups = "drop") |>
  as.data.frame() |>
  print(row.names = FALSE)
cat("Records with an equation above 0.5:", sum(designs$best_weight > 0.5), "of", nrow(designs),
    "; of those, records with at most 0.5 of the weight failing 0.125%:",
    sum(designs$best_weight > 0.5 & designs$weight_failing_p0125 <= 0.5), "\n")

cat("\n6. Weights from the default fit against weights after the refit\n")
w <- eq |>
  dplyr::select(scenario, rep, model, route, wi_full) |>
  tidyr::pivot_wider(names_from = route, values_from = wi_full) |>
  dplyr::filter(!is.na(primary), !is.na(refit))
d <- abs(w$primary - w$refit)
cat("pairs", nrow(w), "; correlation", round(stats::cor(w$primary, w$refit), 3),
    "; median absolute difference", round(stats::median(d), 4),
    "; 90th percentile", round(stats::quantile(d, 0.9), 3), "\n")
top <- eq |>
  dplyr::group_by(scenario, rep, route) |>
  dplyr::slice_max(wi_full, n = 1, with_ties = FALSE) |>
  dplyr::ungroup() |>
  dplyr::select(scenario, rep, route, model) |>
  tidyr::pivot_wider(names_from = route, values_from = model)
cat("Same top-weighted equation:", round(mean(top$primary == top$refit, na.rm = TRUE), 2), "\n")
