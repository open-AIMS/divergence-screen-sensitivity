# Collate the Part 2 outputs into the tables the report reads.
#
#   Rscript analysis/part2_collate.R [<fetched directory> [<output file>]] [--partial]
#
# Reads the per-replicate files fetched by `hpc/part2-hpc.sh fetch` (by default
# into ignore/part2/) and writes data/part2/part2_tables.rds, a list of:
# `scenarios` (with the truths), `a_fits` (arm A, one row per fit),
# `a_necbeta`, `a_timing`, `b_eq` (arm B, one row per equation and route),
# `b_avg` (one row per rule and route), `b_timing` and `meta`. Every
# concentration is on the normalised scale of the design. Stops if an output
# differs from the current scenario definitions or was fitted at another
# bayesnec commit, or if a scenario lacks datasets (R/guard.R).
# `--partial` (pilots only) reports incomplete cells instead of stopping.
args <- commandArgs(trailingOnly = TRUE)
partial <- "--partial" %in% args
args <- args[args != "--partial"]
src <- if (length(args)) args[1] else "ignore/part2"
dest <- if (length(args) >= 2) args[2] else "data/part2/part2_tables.rds"
for (f in c("R/simulate.R", "R/rules.R", "R/part2_average.R", "R/part3_sim.R",
            "R/guard.R")) {
  source(f)
}

design <- part2_read_design("data/part2/design.rds")
sc <- part2_scenarios(design)
truth <- t(vapply(sc$scenario, function(s) part2_truth_all(part2_scenario(design, s)),
                  numeric(4)))
colnames(truth) <- paste0("truth_", colnames(truth))
scenarios <- cbind(sc, as.data.frame(truth))
rownames(scenarios) <- NULL

read_all <- function(dir, pattern) {
  files <- list.files(dir, pattern = pattern, recursive = TRUE, full.names = TRUE)
  lapply(files, readRDS)
}
tag <- function(x, d) {
  if (is.null(d) || !nrow(d)) return(NULL)
  cbind(scenario = x$scenario, rep = x$rep, d, stringsAsFactors = FALSE)
}

a_avg <- read_all(file.path(src, "armA", "average"), "^rep_[0-9]+\\.rds$")
a_sum <- read_all(file.path(src, "armA", "summary"), "^rep_[0-9]+_primary\\.rds$")
b_avg <- read_all(file.path(src, "armB", "average"), "^rep_[0-9]+\\.rds$")
b_sum <- read_all(file.path(src, "armB", "summary"), "^rep_[0-9]+_(primary|refit)\\.rds$")
defs <- sc
defs$prior_type <- design$fit_request$prior_type
guard_outputs(c(a_avg, a_sum, b_avg, b_sum), defs,
              function(s, rep) part2_simulate(s, design, rep), label = "Part 2 outputs")
guard_commit(c(a_avg, a_sum, b_avg, b_sum), guard_allowed_commits(stored = TRUE),
             "Part 2 outputs")
# 100 datasets per scenario, each arm and file kind checked on its own.
count <- function(x, arm) {
  want <- sc$scenario[sc$arm == arm]
  guard_complete(vapply(x, `[[`, "", "scenario"),
                 vapply(x, function(o) as.integer(o$rep), integer(1)),
                 stats::setNames(rep(100L, length(want)), want), partial,
                 paste("Part 2 arm", arm, "datasets"))
}
count(a_avg, "A")
count(a_sum, "A")
count(b_avg, "B")
count(b_sum[vapply(b_sum, function(o) !identical(o$route, "refit"), logical(1))], "B")
count(b_sum[vapply(b_sum, function(o) identical(o$route, "refit"), logical(1))], "B")

a_fits <- dplyr::bind_rows(lapply(a_avg, function(x) tag(x, x$eq)))
a_necbeta <- dplyr::bind_rows(lapply(a_sum, function(x) tag(x, x$necbeta)))
a_timing <- dplyr::bind_rows(lapply(a_sum, function(x) tag(x, x$timing)))
b_eq <- dplyr::bind_rows(lapply(b_avg, function(x) tag(x, x$eq)))
b_avg_tab <- dplyr::bind_rows(lapply(b_avg, function(x) tag(x, x$avg)))
guard_avg_seeds(b_avg_tab, defs, "Part 2 averages")
guard_rules(a_fits, label = "Part 2 arm A verdicts")
guard_rules(b_eq, label = "Part 2 arm B verdicts")
b_timing <- dplyr::bind_rows(lapply(b_sum, function(x) {
  tag(x, cbind(route = if (is.null(x$route)) "primary" else x$route, x$timing))
}))
b_refitted <- dplyr::bind_rows(lapply(b_sum, function(x) {
  if (!identical(x$route, "refit")) return(NULL)
  data.frame(scenario = x$scenario, rep = x$rep,
             n_refitted = length(x$refitted),
             n_refit_errors = length(x$refit_errors))
}))

status <- dplyr::bind_rows(lapply(b_avg, function(x) {
  data.frame(scenario = x$scenario, rep = x$rep, route = names(x$status),
             status = unname(x$status), stringsAsFactors = FALSE)
}))
sessions <- c(lapply(a_avg, `[[`, "session"), lapply(b_avg, `[[`, "session"))
meta <- list(
  n_a = length(a_avg), n_b = length(b_avg), b_status = table(status$status),
  bayesnec_sha = unique(vapply(sessions, function(s) {
    if (is.null(s$bayesnec_sha)) NA_character_ else s$bayesnec_sha
  }, "")),
  loo_note = "averages computed on the HPC under loo 2.10.1",
  a_seconds = vapply(a_avg, `[[`, 0, "seconds"),
  b_seconds = vapply(b_avg, `[[`, 0, "seconds"),
  provenance = unique(unlist(lapply(sessions, function(s) {
    grep("^compendium_commit", s$provenance, value = TRUE)
  }))),
  fit_provenance = unique(unlist(lapply(c(a_sum, b_sum), function(s) {
    grep("^compendium_commit", s$session$provenance, value = TRUE)
  })))
)

out <- list(scenarios = scenarios, a_fits = a_fits, a_necbeta = a_necbeta,
            a_timing = a_timing, b_eq = b_eq, b_avg = b_avg_tab,
            b_timing = b_timing, b_refitted = b_refitted, meta = meta)
saveRDS(out, dest)
cat("arm A fits:", nrow(a_fits), " arm B equations:", nrow(b_eq),
    " arm B averages:", nrow(b_avg_tab), "\n")
print(meta[c("n_a", "n_b", "b_status", "bayesnec_sha", "provenance", "fit_provenance")])
print(scenarios)
