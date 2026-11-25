# Calibration of SBC fits grouped by an independent run's divergent share.
#
#   Rscript analysis/sbc2_check.R [<tables file>]
#
# Coverage of the 95% interval (rank 3 to 96 of 0 to 99, 0.94 expected) of
# the EC10, range EC50, NEC, NSEC and `beta`, with Clopper-Pearson 95%
# intervals and, where a group has at least 50 ranks, the p-value of a
# chi-square test on 10 rank bins; binned by divergent share: the first run's
# default-route ranks by the second run's share (the primary summary), the
# same ranks by their own run's share, and the second run's ranks by the
# first run's share. Every summary is given for each prior set, by source and
# pooled over the sources of that set only. Also the agreement of the two
# runs' shares and the checks on the rebuilt data.
args <- commandArgs(trailingOnly = TRUE)
x <- readRDS(if (length(args)) args[1] else "data/sbc2/sbc2_tables.rds")
options(width = 160)
brk <- c(-Inf, 0, 0.00125, 0.01, 0.05, 0.10, 0.20, 0.40, Inf)
qty <- c("ec10", "ec50r", "nec", "nsec", "beta")

d <- x$draws
cat("Second runs:", nrow(d), " fit errors:", sum(d$fit_error),
    " data identical to the first run:", sum(d$data_match, na.rm = TRUE), "of",
    sum(!is.na(d$data_match)), " true values identical:",
    sum(d$theta_match, na.rm = TRUE), "of", sum(!is.na(d$theta_match)), "\n")
d |>
  dplyr::group_by(prior_type, source, cell) |>
  dplyr::summarise(n = dplyr::n(), errors = sum(fit_error),
                   seconds = round(mean(seconds)), .groups = "drop") |>
  as.data.frame() |> print(row.names = FALSE)

cat("\nDivergent share of the two default runs of each dataset\n")
x$paired |>
  dplyr::filter(route == "primary", quantity == "ec10") |>
  dplyr::group_by(prior_type, source) |>
  dplyr::summarise(n = dplyr::n(),
                   spearman = round(stats::cor(div_first, div_second, method = "spearman"), 2),
                   both_zero = round(mean(div_first == 0 & div_second == 0), 3),
                   first_gt20 = round(mean(div_first > 0.2), 3),
                   second_gt20 = round(mean(div_second > 0.2), 3), .groups = "drop") |>
  as.data.frame() |> print(row.names = FALSE)

chisq_p <- function(rank) {
  if (length(rank) < 50) return(NA_real_)
  stats::chisq.test(tabulate(rank %/% 10L + 1L, 10L), p = rep(0.1, 10))$p.value
}
score <- function(dat, bin_by) {
  dat |>
    dplyr::filter(quantity %in% qty) |>
    dplyr::mutate(bin = cut(.data[[bin_by]], brk), quantity = factor(quantity, qty)) |>
    dplyr::group_by(quantity, bin) |>
    dplyr::summarise(n = dplyr::n(), k = sum(rank >= 3 & rank <= 96),
                     chisq_p = signif(chisq_p(rank), 2), .groups = "drop") |>
    dplyr::mutate(cov95 = round(k / n, 3),
                  lo = round(mapply(function(k, n) stats::binom.test(k, n)$conf.int[1], k, n), 3),
                  hi = round(mapply(function(k, n) stats::binom.test(k, n)$conf.int[2], k, n), 3)) |>
    dplyr::select(quantity, bin, n, cov95, lo, hi, chisq_p)
}
show <- function(title, dat, bin_by) {
  cat("\n", title, "\n", sep = "")
  for (pt in sort(unique(dat$prior_type))) {
    ds <- dat[dat$prior_type == pt, ]
    for (s in sort(unique(ds$source))) {
      cat("prior set", pt, "- source", s, "\n")
      score(ds[ds$source == s, ], bin_by) |> as.data.frame() |> print(row.names = FALSE)
    }
    cat("prior set", pt, "- all its sources\n")
    score(ds, bin_by) |> as.data.frame() |> print(row.names = FALSE)
  }
}
pr <- x$paired
show("First run, default route, by the second run's share (primary summary)",
     pr[pr$route == "primary", ], "div_second")
show("First run, default route, by its own share", pr[pr$route == "primary", ], "div_own")
show("Second run, by the first run's default-route share", pr[pr$route == "second", ],
     "div_first")
show("Second run, by its own share", pr[pr$route == "second", ], "div_own")
