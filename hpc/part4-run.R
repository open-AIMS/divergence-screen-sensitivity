# Run one line of a Part 4 task file.
#
#   Rscript hpc/part4-run.R <task file> <line>
#
# A line is `route name from to`. Route P fixes the prior of SBC cell `name`
# and draws its true values; route C runs SBC draws `from` to `to` of cell
# `name`; route S fits datasets `from` to `to` of Part 4 pipeline scenario
# `name` as Part 3 does. Outputs go under PART3_BASE. Compiled programs go to
# PART2_STAN_CACHE/<name>, which starts as links to PART3_SEED_ROOT/<name>.
args <- commandArgs(trailingOnly = TRUE)
tasks <- utils::read.table(args[1], col.names = c("route", "name", "from", "to"),
                           stringsAsFactors = FALSE)
tk <- tasks[as.integer(args[2]), ]
root <- Sys.getenv("PART3_BASE")
cache <- Sys.getenv("PART2_STAN_CACHE")
seed_root <- Sys.getenv("PART3_SEED_ROOT")
cores <- as.integer(Sys.getenv("PART2_CORES", "4"))
options(mc.cores = cores, brms.backend = "cmdstanr")
for (f in c("R/rules.R", "R/average.R", "R/part1_record.R", "R/simulate.R",
            "R/part2_fit.R", "R/part2_summary.R", "R/part2_run.R",
            "R/part2_average.R", "R/part3_sim.R", "R/part3_run.R",
            "R/part4_sim.R", "R/part4_sbc.R")) {
  source(f)
}
design <- part2_read_design("data/part2/design.rds")
suppressPackageStartupMessages(library(bayesnec))
cat("bayesnec", utils::packageDescription("bayesnec")$RemoteSha, "loo",
    as.character(utils::packageVersion("loo")), "\n")
nm_cache <- file.path(cache, tk$name)
dir.create(nm_cache, recursive = TRUE, showWarnings = FALSE)
if (nzchar(seed_root)) part3_seed_cache(file.path(seed_root, tk$name), nm_cache)
options(cmdstanr_write_stan_file_dir = nm_cache)
stamp <- function(what, status, t0) {
  cat(sprintf("=== %s %s %s %s: %s in %.0f s\n",
              format(Sys.time(), "%Y-%m-%dT%H:%M:%S"), tk$route, tk$name, what,
              status, proc.time()[["elapsed"]] - t0))
}

if (tk$route == "P") {
  cells <- part4_sbc_cells()
  cell <- cells[cells$cell == tk$name, ]
  path <- file.path(root, "sbc", "priors", paste0(tk$name, ".rds"))
  t0 <- proc.time()[["elapsed"]]
  if (!file.exists(path)) {
    dd <- part4_sbc_design(design, cell$design)
    pd <- part4_sbc_prior_draws(cell$equation, dd, seed = 9e8 + cell$cell_index,
                                cores = cores)
    print(pd$prior_summary)
    print(pd$ess)
    part2_save(c(pd, list(cell = cell, session = part2_session())), path)
  }
  stamp("prior", "done", t0)
} else if (tk$route == "C") {
  cells <- part4_sbc_cells()
  cell <- cells[cells$cell == tk$name, ]
  dd <- part4_sbc_design(design, cell$design)
  pd <- readRDS(file.path(root, "sbc", "priors", paste0(tk$name, ".rds")))
  for (i in seq(tk$from, tk$to)) {
    t0 <- proc.time()[["elapsed"]]
    path <- file.path(root, "sbc", "out", tk$name, sprintf("draw_%03d.rds", i))
    if (file.exists(path)) {
      stamp(paste("draw", i), "skipped", t0)
      next
    }
    res <- part4_sbc_one(cell, dd, pd, i, cores)
    res$seconds <- proc.time()[["elapsed"]] - t0
    res$session <- part2_session()
    part2_save(res, path)
    stamp(paste("draw", i), if (is.null(res$error)) "done" else "fit error", t0)
  }
} else if (tk$route == "S") {
  spec <- part4_scenario(design, tk$name)
  prior <- part3_scenario_priors(spec, design, root)
  for (rep in seq(tk$from, tk$to)) {
    t0 <- proc.time()[["elapsed"]]
    status <- part3_run_rep(spec, design, rep, root, prior, cores)
    stamp(paste("rep", rep), status, t0)
  }
} else {
  stop("unknown route ", tk$route)
}
