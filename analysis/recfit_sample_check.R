# Summarise the sample check of plan section 11.
#
#   Rscript analysis/recfit_sample_check.R [<fetched directory> [<output file>]]
#
# Reads check/compare/<scenario>/rep_NNN.rds, written by route K of
# hpc/recfit-run.R and fetched by hand (the check's fits stay on the cluster):
#   rsync -az <host>:<BASE>/recfit/check/compare ignore/recfit/check/
# Each file compares one stored dataset with its whole set fitted again at the
# production commit. Writes data/recfit/sample_check.rds, a list of `sets` (per
# dataset, route and equation: whether the draws, NUTS diagnostics and
# pointwise LOO elpd are identical), `eq` (per dataset: whether each stored
# estimate and diagnostic column is identical, ecxll5 excluded), `alone`
# (ecxll5 of the new set against ecxll5 fitted alone), `avg` (the difference
# between the section 11 averages and the new set's own, by rule),
# `avg_stored` (the section 11 averages against the stored ones) and `meta`.
# Stops if any equation other than ecxll5 differs.
args <- commandArgs(trailingOnly = TRUE)
src <- if (length(args) >= 1) args[1] else "ignore/recfit"
dest <- if (length(args) >= 2) args[2] else "data/recfit/sample_check.rds"
files <- list.files(file.path(src, "check", "compare"), "^rep_[0-9]+\\.rds$",
                    recursive = TRUE, full.names = TRUE)
if (!length(files)) stop("no sample check outputs under ", src, call. = FALSE)
res <- lapply(files, readRDS)
tag <- function(o, d) {
  if (is.null(d) || !NROW(d)) return(NULL)
  cbind(scenario = o$scenario, rep = o$rep, d, stringsAsFactors = FALSE)
}
sets <- dplyr::bind_rows(lapply(res, function(o) tag(o, o$sets)))
alone <- dplyr::bind_rows(lapply(res, function(o) tag(o, o$ecxll5_alone)))
eq <- dplyr::bind_rows(lapply(res, function(o) {
  data.frame(scenario = o$scenario, rep = o$rep, column = names(o$eq_identical),
             identical = unname(o$eq_identical), stringsAsFactors = FALSE)
}))
avg <- dplyr::bind_rows(lapply(res, function(o) tag(o, o$avg_diff)))
avg_stored <- dplyr::bind_rows(lapply(res, function(o) tag(o, o$avg_stored)))
runs <- dplyr::bind_rows(lapply(res, function(o) {
  data.frame(scenario = o$scenario, rep = o$rep, prior_identical = o$prior_identical,
             stored_refitted = paste(o$stored_refitted, collapse = ","),
             new_refitted = paste(o$new_refitted, collapse = ","),
             same_refitted = setequal(setdiff(o$stored_refitted, "ecxll5"),
                                      setdiff(o$new_refitted, "ecxll5")),
             set_s = o$timing$set_s, alone_s = o$timing$alone_s,
             bayesnec_sha = o$session$bayesnec_sha, stringsAsFactors = FALSE)
}))
ok_sets <- with(sets, in_old & in_new & draws_identical & nuts_identical & loo_identical)
bad <- c(
  sprintf("%s dataset %d %s %s: draws %s, NUTS %s, LOO %s, in stored %s, in new %s",
          sets$scenario, sets$rep, sets$route, sets$model, sets$draws_identical,
          sets$nuts_identical, sets$loo_identical, sets$in_old, sets$in_new)[!ok_sets],
  sprintf("%s dataset %d: column %s differs", eq$scenario, eq$rep, eq$column)[!eq$identical],
  sprintf("%s dataset %d: priors differ", runs$scenario, runs$rep)[!runs$prior_identical],
  sprintf("%s dataset %d: refitted %s, stored %s", runs$scenario, runs$rep,
          runs$new_refitted, runs$stored_refitted)[!runs$same_refitted]
)
cat("datasets:", nrow(runs), " equation fits compared:", nrow(sets),
    " identical:", sum(ok_sets), "\n")
print(runs[, c("scenario", "rep", "prior_identical", "same_refitted", "set_s", "alone_s")])
cat("\necxll5 of the new set against ecxll5 fitted alone:\n")
print(alone[, c("scenario", "rep", "route", "in_old", "in_new", "draws_identical",
                "nuts_identical", "loo_identical")])
cat("\nlargest difference between the section 11 averages and the new set's own:\n")
print(stats::aggregate(cbind(weight_removed, ec10_q50, ec50_q50, ne_q50) ~ rule, avg, max))
# A rule that drops the same equations as the stored run reproduces its average
# only where ecxll5 is among them; `none` keeps the refitted ecxll5.
cat("\nlargest difference from the stored averages, rules other than none dropping",
    "the same equations:\n")
same <- avg_stored[avg_stored$same_pass & avg_stored$n_pass == 0 &
                     avg_stored$rule != "none", ]
if (nrow(same)) {
  print(stats::aggregate(cbind(ec10_q50, ec50_q50, ne_q50) ~ rule, same, max, na.action = na.pass))
}
dir.create(dirname(dest), recursive = TRUE, showWarnings = FALSE)
saveRDS(list(runs = runs, sets = sets, eq = eq, alone = alone, avg = avg,
             avg_stored = avg_stored,
             meta = list(bayesnec_sha = unique(runs$bayesnec_sha), problems = bad)),
        dest)
if (length(bad)) {
  stop("the sample check found differences other than in ecxll5:\n",
       paste(bad, collapse = "\n"), call. = FALSE)
}
cat("\nevery equation other than ecxll5 is identical to the stored fit\n")
