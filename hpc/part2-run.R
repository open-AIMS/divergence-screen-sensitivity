# Run lines of a Part 2 task file.
#
#   Rscript hpc/part2-run.R <task file> <line> [<line> ...]
#
# Each line of the task file is `route scenario from to`, where route is A, B
# or Brefit. Outputs go under PART2_ROOT. Compiled Stan programs are cached in
# PART2_STAN_CACHE/<scenario>; give each concurrent task its own
# PART2_STAN_CACHE, because cmdstanr does not lock its cache. PART2_TEST=1 runs
# a short smoke test instead of the specified sampler settings.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) stop("usage: part2-run.R <task file> <line> [<line> ...]")
tasks <- utils::read.table(args[1], col.names = c("route", "scenario", "from", "to"),
                           stringsAsFactors = FALSE)
lines <- as.integer(args[-1])
root <- Sys.getenv("PART2_ROOT")
cache <- Sys.getenv("PART2_STAN_CACHE")
cores <- as.integer(Sys.getenv("PART2_CORES", "4"))
if (!nzchar(root) || !nzchar(cache)) stop("set PART2_ROOT and PART2_STAN_CACHE")
options(mc.cores = cores, brms.backend = "cmdstanr")

for (f in c("R/simulate.R", "R/part2_fit.R", "R/part2_summary.R", "R/part2_run.R")) {
  source(f)
}
design <- part2_read_design("data/part2/design.rds")
suppressPackageStartupMessages(library(bayesnec))
d <- utils::packageDescription("bayesnec")
cat("bayesnec", d$Version, d$RemoteSha, "from", find.package("bayesnec"), "\n")

# A smoke test samples briefly and, for a set, fits two equations only.
test <- identical(Sys.getenv("PART2_TEST"), "1")
if (test) {
  short <- list(chains = 2, iter = 400, warmup = 200)
  part2_bnec_full <- part2_bnec
  part2_bnec <- function(data, model, prior, seed, design, cores = 4, ...) {
    if (identical(model, "decline")) {
      model <- c("nec4param", "ecxll4")
      prior <- prior[model]
    }
    do.call(part2_bnec_full, c(list(data, model, prior, seed, design, cores), short))
  }
  part2_refit_args <- list(control = list(adapt_delta = 0.99, max_treedepth = 12),
                           iter = 400, warmup = 200, thin = 2)
}

for (i in lines) {
  tk <- tasks[i, ]
  spec <- part2_scenario(design, tk$scenario)
  scenario_cache <- file.path(cache, tk$scenario)
  dir.create(scenario_cache, recursive = TRUE, showWarnings = FALSE)
  options(cmdstanr_write_stan_file_dir = scenario_cache)
  prior <- if (tk$route %in% c("A", "B")) {
    part2_scenario_priors(spec, design, root)
  }
  for (rep in seq(tk$from, tk$to)) {
    t0 <- proc.time()[["elapsed"]]
    status <- switch(tk$route,
      A = part2_run_a(spec, design, rep, root, prior, cores),
      B = part2_run_b(spec, design, rep, root, prior, cores),
      Brefit = part2_run_b_refit(spec, design, rep, root, cores),
      stop("unknown route ", tk$route)
    )
    cat(sprintf("=== %s %s %s rep %d: %s in %.0f s\n",
                format(Sys.time(), "%Y-%m-%dT%H:%M:%S"), tk$route,
                tk$scenario, rep, status, proc.time()[["elapsed"]] - t0))
  }
}
