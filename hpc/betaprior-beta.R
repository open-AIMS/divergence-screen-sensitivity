# Summarise the posterior of `beta`, and of `nec`, of every equation in the
# stored primary fits of the betaprior pipeline and its comparators. Nothing is
# refitted.
#
#   Rscript hpc/betaprior-beta.R <task file> <line>
#
# A line is `scenario source from to`: the fits of datasets `from` to `to`
# under <divsens>/<source>/fits/<scenario>/. Writes one data frame, one row per
# dataset and equation, to PART3_BASE/beta_post/<scenario>.rds.
args <- commandArgs(trailingOnly = TRUE)
tasks <- utils::read.table(args[1], col.names = c("name", "source", "from", "to"),
                           stringsAsFactors = FALSE)
tk <- tasks[as.integer(args[2]), ]
root <- Sys.getenv("PART3_BASE")
divsens <- dirname(root)
source("R/rules.R")
suppressPackageStartupMessages(library(bayesnec))
cat("bayesnec", utils::packageDescription("bayesnec")$RemoteSha, "\n")
probs <- c(q025 = 0.025, q05 = 0.05, q25 = 0.25, q50 = 0.5, q75 = 0.75, q95 = 0.95,
           q975 = 0.975)

# The single column of draws of non-linear parameter `par`, or NULL.
par_draws <- function(d, par) {
  v <- grep(paste0("^b_", par, "_"), posterior::variables(d), value = TRUE)
  if (length(v) > 1L) stop("more than one column for ", par, ": ", paste(v, collapse = ", "))
  if (length(v) == 0L) NULL else as.numeric(d[[v]])
}
quants <- function(x, par) {
  q <- if (is.null(x)) rep(NA_real_, length(probs)) else stats::quantile(x, probs, names = FALSE)
  stats::setNames(as.list(q), paste0(par, "_", names(probs)))
}
one_fit <- function(rep) {
  path <- file.path(divsens, tk$source, "fits", tk$name, sprintf("rep_%03d_primary.rds", rep))
  if (!file.exists(path)) stop("missing ", path)
  fits <- equation_fits(readRDS(path))
  do.call(rbind, lapply(names(fits), function(m) {
    f <- fits[[m]]
    d <- posterior::as_draws_df(f)
    b <- par_draws(d, "beta")
    n <- par_draws(d, "nec")
    pr <- f$prior
    pb <- unique(pr$prior[pr$nlpar == "beta" & pr$class == "b" & nzchar(pr$prior)])
    data.frame(
      scenario = tk$name, source = tk$source, rep = rep, model = m,
      prior_beta = if (length(pb) == 1L) pb else NA_character_,
      n_draws = nrow(d),
      beta_mean = if (is.null(b)) NA_real_ else mean(b),
      beta_sd = if (is.null(b)) NA_real_ else stats::sd(b),
      quants(b, "beta"), quants(n, "nec"),
      cor_beta_nec = if (is.null(b) || is.null(n)) NA_real_ else
        stats::cor(b, n, method = "spearman"),
      stringsAsFactors = FALSE
    )
  }))
}
t0 <- proc.time()[["elapsed"]]
out <- do.call(rbind, lapply(seq(tk$from, tk$to), function(r) {
  x <- one_fit(r)
  invisible(gc())
  x
}))
dest <- file.path(root, "beta_post", paste0(tk$name, ".rds"))
dir.create(dirname(dest), recursive = TRUE, showWarnings = FALSE)
tmp <- paste0(dest, ".tmp", Sys.getpid())
saveRDS(out, tmp)
if (!file.rename(tmp, dest)) stop("could not write ", dest)
cat(sprintf("=== %s: %d rows from %d fits in %.0f s\n", tk$name, nrow(out),
            tk$to - tk$from + 1L, proc.time()[["elapsed"]] - t0))
