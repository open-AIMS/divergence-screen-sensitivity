# Equivalence check of the fast model-average route (R/average.R) against
# amend(x, drop = failed) followed by ecx(), nsec() and nec(), for the records
# named on the command line, two rules each. Run locally from the compendium
# root:
#   nice -n 19 Rscript analysis/part1_equivalence.R R44 R51 R09
# Writes data/part1/equivalence_<id>.rds, with concentrations divided by the
# record's conc_scale.

.libPaths(c(path.expand("~/R/lib-divsens-bd160b83"), .libPaths()))
suppressPackageStartupMessages({
  library(bayesnec)
})
for (f in c("R/rules.R", "R/average.R", "R/part1_record.R")) source(f)

ids <- commandArgs(trailingOnly = TRUE)
cores <- as.integer(Sys.getenv("DIVSENS_CORES", "2"))
key <- utils::read.csv("private/record_key.csv", stringsAsFactors = FALSE)
root <- "/mnt/c/Rworking/Hg_DGVs"
dir.create("data/part1", showWarnings = FALSE, recursive = TRUE)

quiet <- function(expr) suppressWarnings(suppressMessages(expr))
as_row <- function(q, what) {
  stats::setNames(as.numeric(q[1:3]), paste(what, c("q50", "q025", "q975"),
                                             sep = "_"))
}

for (id in ids) {
  t0 <- Sys.time()
  x <- readRDS(file.path(root, key$primary[key$anon_id == id]))
  scale <- reporting_scale(x)
  tab <- sampling_table(x)
  verdicts <- apply_rules(tab)
  models <- names(x$mod_fits)
  est <- parallel::mclapply(models, function(m) {
    equation_estimates(x, m, scale$xform)
  }, mc.cores = cores, mc.preschedule = FALSE)
  names(est) <- models
  t_est <- as.numeric(Sys.time() - t0, units = "secs")
  cat(id, ": scale", scale$x_fit, "; per-equation draws for", length(models),
      "equations in", round(t_est), "s\n")

  # The unscreened set against nec() on the stored object, which reads the
  # stored w_ne_posterior rather than recomputing it.
  stored <- stored_index(x)
  fast_stored <- summarise_mixture(est, stored$index)
  ref_nec <- as_row(quiet(nec(x, xform = scale$xform)), "ne")
  stored_cmp <- data.frame(
    anon_id = id, quantity = names(ref_nec),
    reference = unname(ref_nec) / scale$conc_scale,
    fast = unlist(fast_stored[names(ref_nec)]) / scale$conc_scale
  )

  # Two rules that drop at least one equation and keep at least two, with
  # different drop sets where the record allows. The smallest passing sets
  # come first, because the reference recomputes every passing equation.
  cand <- Filter(function(v) length(v$fail) > 0 && length(v$pass) >= 2,
                 verdicts)
  distinct <- cand[!duplicated(lapply(cand, `[[`, "fail"))]
  if (length(distinct) >= 2) cand <- distinct
  cand <- cand[order(vapply(cand, function(v) length(v$pass), integer(1)))]
  cand <- utils::head(cand, 2)
  ctl <- weight_controls(x)
  out <- list()
  for (r in names(cand)) {
    seed <- 4242 + match(r, divergence_rules()$rule)
    t1 <- Sys.time()
    set.seed(seed)
    y <- quiet(amend(x, drop = cand[[r]]$fail))
    ref <- c(
      as_row(quiet(ecx(y, ecx_val = 10, xform = scale$xform)), "ec10"),
      as_row(quiet(ecx(y, ecx_val = 50, xform = scale$xform)), "ec50"),
      as_row(quiet(nsec(y, xform = scale$xform)), "nsec"),
      as_row(quiet(nec(y, xform = scale$xform)), "ne")
    )
    t_ref <- as.numeric(Sys.time() - t1, units = "secs")
    t2 <- Sys.time()
    rw <- reweighted_index(est, cand[[r]]$pass, ctl, seed)
    fast <- summarise_mixture(est, rw$index)
    t_fast <- as.numeric(Sys.time() - t2, units = "secs")
    wi_ref <- stats::setNames(y$mod_stats$wi, y$mod_stats$model)
    out[[r]] <- list(
      estimates = data.frame(
        anon_id = id, rule = r, quantity = names(ref),
        reference = unname(ref) / scale$conc_scale,
        fast = unlist(fast[names(ref)]) / scale$conc_scale
      ),
      weights = data.frame(
        anon_id = id, rule = r, model = names(rw$wi),
        reference = unname(wi_ref[names(rw$wi)]), fast = unname(rw$wi)
      ),
      draw_seed = c(reference = y$w_draw_seed, fast = rw$draw_seed),
      dropped = cand[[r]]$fail,
      seconds = c(amend_and_estimators = t_ref, fast = t_fast)
    )
    cat(id, r, ": dropped", paste(cand[[r]]$fail, collapse = ","),
        "; max |weight diff|",
        signif(max(abs(out[[r]]$weights$reference - out[[r]]$weights$fast)), 3),
        "; max rel estimate diff",
        signif(max(abs(out[[r]]$estimates$reference / out[[r]]$estimates$fast - 1)), 3),
        "; draw seed equal", identical(unname(out[[r]]$draw_seed[1]),
                                       unname(out[[r]]$draw_seed[2])),
        "; reference", round(t_ref), "s, fast", round(t_fast, 2), "s\n")
  }
  saveRDS(list(id = id, x_fit = scale$x_fit, n_eq = length(models),
               seconds_draws = t_est, stored = stored_cmp, rules = out),
          file.path("data/part1", paste0("equivalence_", id, ".rds")))
  rm(x, est, y)
  gc(verbose = FALSE)
}
