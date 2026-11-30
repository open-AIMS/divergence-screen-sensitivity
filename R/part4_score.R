# Scoring of the Part 4 SBC ranks: divergence bins, rank-based coverage,
# simultaneous ECDF bands and a chi-square test of uniformity.
#
# Every stratum tested for uniformity must be defined from the data or the
# sampler's output only. A subset chosen by the true value (a finite truth, a
# flat or rising curve) breaks the SBC guarantee and is descriptive only.

#' Labels of the divergence-share bins
#' @noRd
part4_bin_levels <- c("0", "≤ 0.125%", "≤ 1%", "≤ 5%", "> 5%")

#' Divergence-share bin of a fit
#' @param r Share of divergent transitions, from `sbc_diag$div_ratio`.
#' @noRd
part4_div_bin <- function(r) {
  cut(r, c(-Inf, 0, 0.00125, 0.01, 0.05, Inf), labels = part4_bin_levels)
}

#' Edges of the divergent-share bins of the SBC summaries in the check scripts
#'
#' These bins are finer above 5% than those of `part4_div_bin()`.
#' @noRd
part4_div_breaks <- c(-Inf, 0, 0.00125, 0.01, 0.05, 0.10, 0.20, 0.40, Inf)

#' Whether a rank lies inside the central interval at a level
#'
#' Reads the rank as the fraction u = (rank + 0.5) / (L + 1). A censored truth
#' tied with censored draws has a random rank, so it is covered only as often
#' as the tie-break places it inside.
#' @noRd
part4_cov_rank <- function(rank, L, level) {
  u <- (rank + 0.5) / (L + 1)
  u > (1 - level) / 2 & u < (1 + level) / 2
}

#' Expected coverage of `part4_cov_rank()` under uniform ranks
#'
#' With L = 99 this is 0.50, 0.80 and 0.94 at the 50%, 80% and 95% levels.
#' @noRd
part4_cov_expected <- function(level, L = 99L) {
  mean(part4_cov_rank(0:L, L, level))
}

#' Adjusted pointwise level of the simultaneous ECDF band
#'
#' Uses `bayesplot`'s optimisation for one chain (Säilynoja et al. 2022) with
#' K = L + 1 evaluation points, which is exact for ranks 0 to L. Cached by N.
#' @noRd
part4_gamma <- local({
  cache <- list()
  function(N, L = 99L, prob = 0.95) {
    key <- paste(N, L, prob)
    if (is.null(cache[[key]])) {
      cache[[key]] <<- bayesplot:::adjust_gamma(N = N, K = L + 1L, prob = prob)
    }
    cache[[key]]
  }
})

#' ECDF difference of ranks with its simultaneous band
#'
#' @return A data frame with `z` (k / (L + 1), k = 1 to L), `diff` (the ECDF of
#'   the ranks at z minus z), and `lower` and `upper` (the band, as
#'   differences).
#' @noRd
part4_ecdf_diff <- function(rank, L = 99L, prob = 0.95) {
  N <- length(rank)
  K <- L + 1L
  z <- seq_len(L) / K
  counts <- cumsum(tabulate(rank + 1L, K))[seq_len(L)]
  g <- part4_gamma(N, L, prob)
  data.frame(z = z, diff = counts / N - z,
             lower = stats::qbinom(g / 2, N, z) / N - z,
             upper = stats::qbinom(1 - g / 2, N, z) / N - z)
}

#' Fewest ranks for the tests of uniformity
#'
#' At this minimum the expected count in each of the `part4_chisq_bins`
#' chi-square bins is five.
#' @noRd
part4_chisq_min <- 50L

#' Number of rank bins of the chi-square test of uniformity
#' @noRd
part4_chisq_bins <- 10L

#' Chi-square p-value of ranks 0 to L against a uniform distribution
#'
#' Bins the ranks into `part4_chisq_bins` bins of equal width, so L + 1 must be
#' a multiple of it. Returns NA for fewer than `part4_chisq_min` ranks.
#' @noRd
part4_chisq_p <- function(rank, L = 99L) {
  if (length(rank) < part4_chisq_min) return(NA_real_)
  bins <- tabulate(rank %/% ((L + 1L) / part4_chisq_bins) + 1L, part4_chisq_bins)
  stats::chisq.test(bins, p = rep(1 / part4_chisq_bins, part4_chisq_bins))$p.value
}

#' Uniformity tests and coverage of one stratum of ranks
#'
#' Coverage needs at least 10 ranks and the tests at least `part4_chisq_min`.
#' @return A one-row data frame: `n`, `chisq_p` (`part4_chisq_p()`), `outside`
#'   (the ECDF leaves the simultaneous 95% band), coverage at 50%, 80% and 95%
#'   (`cov50`, `cov80`, `cov95`), and the shares with the truth below or above
#'   the 95% interval (`miss_lo`, `miss_hi`, each 0.03 in expectation at
#'   L = 99).
#' @noRd
part4_rank_summary <- function(rank, L = 99L) {
  n <- length(rank)
  if (n < 10) {
    return(data.frame(n = n, chisq_p = NA_real_, outside = NA, cov50 = NA_real_,
                      cov80 = NA_real_, cov95 = NA_real_, miss_lo = NA_real_,
                      miss_hi = NA_real_))
  }
  chisq_p <- NA_real_
  outside <- NA
  if (n >= part4_chisq_min) {
    chisq_p <- part4_chisq_p(rank, L)
    e <- part4_ecdf_diff(rank, L)
    outside <- any(e$diff < e$lower | e$diff > e$upper)
  }
  u <- (rank + 0.5) / (L + 1)
  data.frame(n = n, chisq_p = chisq_p, outside = outside,
             cov50 = mean(part4_cov_rank(rank, L, 0.5)),
             cov80 = mean(part4_cov_rank(rank, L, 0.8)),
             cov95 = mean(part4_cov_rank(rank, L, 0.95)),
             miss_lo = mean(u <= 0.025), miss_hi = mean(u >= 0.975))
}

#' Share of a decline explained by a single step
#'
#' Fits, by least squares, a curve that is constant up to one concentration
#' and constant above it, for every split between adjacent concentrations, and
#' returns the share of the between-concentration sum of squares that the best
#' split explains. A value near 1 means the data look like a step, so that the
#' likelihood is flat in the rate of any curve steep enough to fall within the
#' gap. It is a function of the data only.
#' @param y Responses.
#' @param x Concentrations, with replicates.
#' @noRd
part4_step_share <- function(y, x) {
  lv <- sort(unique(x))
  g <- match(x, lv)
  m <- tapply(y, g, mean)
  n <- tabulate(g, length(lv))
  between <- sum(n * (m - mean(y))^2)
  if (between <= 0) return(NA_real_)
  best <- max(vapply(seq_len(length(lv) - 1L), function(j) {
    lo <- g <= j
    sum(lo) * (mean(y[lo]) - mean(y))^2 + sum(!lo) * (mean(y[!lo]) - mean(y))^2
  }, numeric(1)))
  best / between
}
