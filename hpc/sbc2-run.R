# Run one line of an sbc2 task file.
#
#   Rscript hpc/sbc2-run.R <task file> <line>
#
# A line is `C name from to`: second runs of draws `from` to `to` of SBC cell
# `name` (see sbc2_cells()). The prior and the first run's outputs are read in
# place from the cell's source directory beside PART3_BASE; outputs go to
# PART3_BASE/sbc/out/<name>/. Compiled programs go to PART2_STAN_CACHE/<name>,
# which starts as links to the source's seed cache, so a cell whose first run
# compiled its program does not compile it again.
args <- commandArgs(trailingOnly = TRUE)
tasks <- utils::read.table(args[1], col.names = c("route", "name", "from", "to"),
                           stringsAsFactors = FALSE)
tk <- tasks[as.integer(args[2]), ]
root <- Sys.getenv("PART3_BASE")
divsens <- dirname(root)
cache <- Sys.getenv("PART2_STAN_CACHE")
seed_root <- Sys.getenv("PART3_SEED_ROOT")
cores <- as.integer(Sys.getenv("PART2_CORES", "4"))
options(mc.cores = cores, brms.backend = "cmdstanr")
for (f in c("R/rules.R", "R/average.R", "R/part1_record.R", "R/simulate.R",
            "R/part2_fit.R", "R/part2_summary.R", "R/part2_run.R",
            "R/part2_average.R", "R/part3_sim.R", "R/part3_run.R",
            "R/part4_sim.R", "R/part4_sbc.R", "R/part5_sbc.R", "R/logaxis.R",
            "R/dense.R", "R/priorset.R", "R/sbc2.R")) {
  source(f)
}
design <- part2_read_design("data/part2/design.rds")
suppressPackageStartupMessages(library(bayesnec))
cat("bayesnec", utils::packageDescription("bayesnec")$RemoteSha, "\n")
if (tk$route != "C") stop("unknown route ", tk$route)
cells <- sbc2_cells()
cell <- cells[cells$cell == tk$name, ]
if (nrow(cell) != 1L) stop("unknown cell ", tk$name)
if (!cell$in_sbc2) stop(tk$name, " takes its runs from the refits of plan section 11")
nm_cache <- file.path(cache, tk$name)
dir.create(nm_cache, recursive = TRUE, showWarnings = FALSE)
if (nzchar(seed_root)) {
  # The source's seed cache sits at the same path under its own directory.
  sha_dir <- basename(dirname(seed_root))
  part3_seed_cache(file.path(divsens, cell$source, "stan-cache", sha_dir, "seed",
                             tk$name), nm_cache)
  part3_seed_cache(file.path(seed_root, tk$name), nm_cache)
}
options(cmdstanr_write_stan_file_dir = nm_cache)
stamp <- function(what, status, t0) {
  cat(sprintf("=== %s %s %s %s: %s in %.0f s\n",
              format(Sys.time(), "%Y-%m-%dT%H:%M:%S"), tk$route, tk$name, what,
              status, proc.time()[["elapsed"]] - t0))
}
dd <- sbc2_design(design, cell)
pd <- readRDS(sbc2_source_paths(divsens, cell, 1L)$prior)
for (i in seq(tk$from, tk$to)) {
  t0 <- proc.time()[["elapsed"]]
  path <- file.path(root, "sbc", "out", tk$name, sprintf("draw_%03d.rds", i))
  if (file.exists(path)) {
    stamp(paste("draw", i), "skipped", t0)
    next
  }
  res <- sbc2_one(cell, dd, pd, i, sbc2_source_paths(divsens, cell, i)$first, cores)
  res$seconds <- proc.time()[["elapsed"]] - t0
  res$session <- part2_session()
  part2_save(res, path)
  stamp(paste("draw", i), if (is.null(res$error)) {
    paste0("done, data_match ", res$data_match)
  } else {
    "fit error"
  }, t0)
  rm(res)
  invisible(gc())
}
