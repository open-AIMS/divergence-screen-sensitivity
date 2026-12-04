# Refit one record under one prior set (plan section 11).
#
#   Rscript hpc/records-run.R <task file> <line>
#
# A line is `id prior_type`. Reads <divsens>/fits/<id>/primary.rds once its
# SHA-256 matches the key on the cluster (<divsens>/private/record_key.csv),
# fits the record's request under `prior_type`, and writes the tables to
# PART3_BASE/out/<id>_<tag>.rds and the fits to PART3_BASE/fits/<id>/.
# Compiled programs go to PART2_STAN_CACHE/<id>, as each record's priors give
# it its own programs.
args <- commandArgs(trailingOnly = TRUE)
tasks <- utils::read.table(args[1], col.names = c("id", "prior_type"),
                           stringsAsFactors = FALSE)
tk <- tasks[as.integer(args[2]), ]
root <- Sys.getenv("PART3_BASE")
divsens <- dirname(root)
cache <- Sys.getenv("PART2_STAN_CACHE")
cores <- as.integer(Sys.getenv("PART2_CORES", "4"))
options(mc.cores = cores, brms.backend = "cmdstanr")
for (f in c("R/rules.R", "R/average.R", "R/part1_record.R", "R/simulate.R",
            "R/part2_fit.R", "R/part2_summary.R", "R/part2_run.R",
            "R/part2_average.R", "R/part3_sim.R", "R/guard.R", "R/records.R")) {
  source(f)
}
suppressPackageStartupMessages(library(bayesnec))
sha <- utils::packageDescription("bayesnec")$RemoteSha
cat("bayesnec", sha, "loo", as.character(utils::packageVersion("loo")), "\n")
if (!identical(sha, guard_production_commit)) {
  stop("bayesnec ", sha, " is not the production commit", call. = FALSE)
}
nm_cache <- file.path(cache, tk$id)
dir.create(nm_cache, recursive = TRUE, showWarnings = FALSE)
options(cmdstanr_write_stan_file_dir = nm_cache)

key <- utils::read.csv(file.path(divsens, "private", "record_key.csv"),
                       stringsAsFactors = FALSE)
k <- key[key$anon_id == tk$id, ]
if (nrow(k) != 1L || is.na(k$conc_scale) || !nzchar(k$sha_primary)) {
  stop("the key has no complete row for ", tk$id, call. = FALSE)
}
path <- file.path(divsens, "fits", tk$id, "primary.rds")
got <- strsplit(system2("sha256sum", shQuote(path), stdout = TRUE), " ")[[1]][1]
if (!identical(got, k$sha_primary)) {
  stop("the stored fit of ", tk$id, " does not match the key", call. = FALSE)
}

t0 <- proc.time()[["elapsed"]]
status <- records_run(tk$id, tk$prior_type, path, root, k$conc_scale, cores)
cat(sprintf("=== %s %s %s: %s in %.0f s\n", format(Sys.time(), "%Y-%m-%dT%H:%M:%S"),
            tk$id, tk$prior_type, status, proc.time()[["elapsed"]] - t0))
if (identical(status, "done")) {
  out <- readRDS(records_paths(root, tk$id, tk$prior_type)$out)
  print(out$timing)
  cat("refitted:", length(out$refitted), " failed:", length(out$models$failed),
      " data_match:", out$data_match, " family_match:", out$family_match,
      " prior entries differing:", sum(out$prior_check$n_other_differ), "\n")
}
