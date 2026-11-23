# Run one line of a Part 3 task file.
#
#   Rscript hpc/part3-run.R <task file> <line>
#
# A line is `route scenario from to`. Route S simulates, fits, refits and
# averages datasets of a Part 3 scenario; route R averages Part 2's arm B fits
# again under the rules of Part 3. Outputs go under PART3_BASE. Compiled
# programs go to PART2_STAN_CACHE/<scenario>, which starts as links to
# PART3_SEED_ROOT/<scenario> where that exists.
args <- commandArgs(trailingOnly = TRUE)
tasks <- utils::read.table(args[1], col.names = c("route", "scenario", "from", "to"),
                           stringsAsFactors = FALSE)
tk <- tasks[as.integer(args[2]), ]
root <- Sys.getenv("PART3_BASE")
cache <- Sys.getenv("PART2_STAN_CACHE")
seed_root <- Sys.getenv("PART3_SEED_ROOT")
cores <- as.integer(Sys.getenv("PART2_CORES", "4"))
options(mc.cores = cores, brms.backend = "cmdstanr")
for (f in c("R/rules.R", "R/average.R", "R/part1_record.R", "R/simulate.R",
            "R/part2_fit.R", "R/part2_summary.R", "R/part2_run.R",
            "R/part2_average.R", "R/part3_sim.R", "R/part3_run.R")) {
  source(f)
}
design <- part2_read_design("data/part2/design.rds")
suppressPackageStartupMessages(library(bayesnec))
cat("bayesnec", utils::packageDescription("bayesnec")$RemoteSha, "loo",
    as.character(utils::packageVersion("loo")), "\n")
if (tk$route == "S") {
  spec <- part3_scenario(design, tk$scenario)
  sc_cache <- file.path(cache, tk$scenario)
  dir.create(sc_cache, recursive = TRUE, showWarnings = FALSE)
  if (nzchar(seed_root)) part3_seed_cache(file.path(seed_root, tk$scenario), sc_cache)
  options(cmdstanr_write_stan_file_dir = sc_cache)
  prior <- part3_scenario_priors(spec, design, root)
} else {
  spec <- part2_scenario(design, tk$scenario)
}
for (rep in seq(tk$from, tk$to)) {
  t0 <- proc.time()[["elapsed"]]
  status <- switch(tk$route,
    S = part3_run_rep(spec, design, rep, root, prior, cores),
    R = part3_reaverage_b(spec, rep, file.path(dirname(root), "part2", "armB"),
                          root, cores),
    stop("unknown route ", tk$route)
  )
  cat(sprintf("=== %s %s %s rep %d: %s in %.0f s\n",
              format(Sys.time(), "%Y-%m-%dT%H:%M:%S"), tk$route, tk$scenario,
              rep, status, proc.time()[["elapsed"]] - t0))
}
