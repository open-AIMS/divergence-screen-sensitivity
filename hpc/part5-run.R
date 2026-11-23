# Run one line of a Part 5 task file.
#
#   Rscript hpc/part5-run.R <task file> <line>
#
# A line is `route name from to`. Route P fixes the prior of binomial cell
# `name` and draws its true values; route C runs SBC draws `from` to `to` of
# cell `name`. The NSEC cells read Part 4's prior files, copied into
# PART3_BASE/sbc/priors before the run. Outputs go under PART3_BASE.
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
            "R/part4_sim.R", "R/part4_sbc.R", "R/part5_sbc.R")) {
  source(f)
}
design <- part2_read_design("data/part2/design.rds")
suppressPackageStartupMessages(library(bayesnec))
cat("bayesnec", utils::packageDescription("bayesnec")$RemoteSha, "\n")
nm_cache <- file.path(cache, tk$name)
dir.create(nm_cache, recursive = TRUE, showWarnings = FALSE)
if (nzchar(seed_root)) part3_seed_cache(file.path(seed_root, tk$name), nm_cache)
options(cmdstanr_write_stan_file_dir = nm_cache)
stamp <- function(what, status, t0) {
  cat(sprintf("=== %s %s %s %s: %s in %.0f s\n",
              format(Sys.time(), "%Y-%m-%dT%H:%M:%S"), tk$route, tk$name, what,
              status, proc.time()[["elapsed"]] - t0))
}
cells <- part5_cells()
cell <- cells[cells$cell == tk$name, ]
if (nrow(cell) != 1L) stop("unknown cell ", tk$name)
dd <- part5_sbc_design(design, cell)
prior_path <- file.path(root, "sbc", "priors", paste0(tk$name, ".rds"))

if (tk$route == "P") {
  t0 <- proc.time()[["elapsed"]]
  if (!file.exists(prior_path)) {
    pd <- part5_sbc_prior_draws(cell$equation, dd, seed = 9e8 + cell$cell_index,
                                cores = cores)
    print(pd$prior_summary)
    print(pd$ess)
    part2_save(c(pd, list(cell = cell, session = part2_session())), prior_path)
  }
  stamp("prior", "done", t0)
} else if (tk$route == "C") {
  pd <- readRDS(prior_path)
  for (i in seq(tk$from, tk$to)) {
    t0 <- proc.time()[["elapsed"]]
    path <- file.path(root, "sbc", "out", tk$name, sprintf("draw_%03d.rds", i))
    if (file.exists(path)) {
      stamp(paste("draw", i), "skipped", t0)
      next
    }
    res <- part5_sbc_one(cell, dd, pd, i, cores)
    res$seconds <- proc.time()[["elapsed"]] - t0
    res$session <- part2_session()
    part2_save(res, path)
    stamp(paste("draw", i), if (is.null(res$error)) "done" else "fit error", t0)
    # Part 4 tasks grew to 7.5 GB over 40 draws; the request is 8 GB.
    rm(res)
    invisible(gc())
  }
} else {
  stop("unknown route ", tk$route)
}
