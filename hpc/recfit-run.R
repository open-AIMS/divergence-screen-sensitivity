# Run one line of a recfit task file (plan section 11).
#
#   Rscript hpc/recfit-run.R <task file> <line>
#
# A line is `route name from to`:
# - K: the sample check of stored datasets `from` to `to` of scenario `name`;
# - S: refit `ecxll5` for those datasets and average both routes again;
# - P: rebuild the prior file of refitted SBC cell `name`;
# - C: first and second runs of draws `from` to `to` of that cell.
# Stored fits and prior files are read in place from the source directory
# beside PART3_BASE; nothing read is written. Outputs go under PART3_BASE, and
# the `ecxll5` fits to PART3_BASE/ecxll5/, where the stacking check reads them.
# Compiled programs go to PART2_STAN_CACHE/<name>, which starts as links to the
# source's seed cache and to PART3_SEED_ROOT/<name>.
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
            "R/dense.R", "R/priorset.R", "R/sbc2.R", "R/stacking.R", "R/guard.R",
            "R/recfit.R")) {
  source(f)
}
design <- part2_read_design("data/part2/design.rds")
suppressPackageStartupMessages(library(bayesnec))
sha <- utils::packageDescription("bayesnec")$RemoteSha
cat("bayesnec", sha, "loo", as.character(utils::packageVersion("loo")), "\n")
if (!identical(sha, guard_production_commit)) {
  stop("bayesnec ", sha, " is not the production commit", call. = FALSE)
}
stamp <- function(what, status, t0) {
  cat(sprintf("=== %s %s %s %s: %s in %.0f s\n",
              format(Sys.time(), "%Y-%m-%dT%H:%M:%S"), tk$route, tk$name, what,
              status, proc.time()[["elapsed"]] - t0))
}

if (tk$route %in% c("K", "S")) {
  spec <- recfit_scenario(design, tk$name)
} else if (tk$route %in% c("P", "C")) {
  cells <- recfit_sbc_cells(design)
  cell <- cells[cells$cell == tk$name, ]
  if (nrow(cell) != 1L) stop("unknown cell ", tk$name)
  spec <- list(source = cell$source)
} else {
  stop("unknown route ", tk$route)
}
nm_cache <- file.path(cache, tk$name)
dir.create(nm_cache, recursive = TRUE, showWarnings = FALSE)
if (nzchar(seed_root)) {
  # The source's seed cache holds the programs of every equation other than
  # ecxll5, whose code is unchanged at the production commit.
  sha_dir <- basename(dirname(seed_root))
  src_dir <- strsplit(spec$source, "/", fixed = TRUE)[[1]][1]
  part3_seed_cache(file.path(divsens, src_dir, "stan-cache", sha_dir, "seed", tk$name),
                   nm_cache)
  part3_seed_cache(file.path(seed_root, tk$name), nm_cache)
}
options(cmdstanr_write_stan_file_dir = nm_cache)

if (tk$route %in% c("K", "S")) {
  run <- if (tk$route == "K") recfit_check_rep else recfit_run_rep
  for (rep in seq(tk$from, tk$to)) {
    t0 <- proc.time()[["elapsed"]]
    status <- run(spec, design, rep, divsens, root, cores)
    stamp(paste("rep", rep), status, t0)
    invisible(gc())
  }
} else {
  dd <- sbc2_design(design, cell)
  pa <- recfit_sbc_paths(root, cell, 1L)
  stored <- sbc2_source_paths(divsens, cell, 1L)
  if (tk$route == "P") {
    t0 <- proc.time()[["elapsed"]]
    if (file.exists(pa$prior)) {
      old <- readRDS(pa$prior)
      if (!identical(old$session$bayesnec_sha, sha)) {
        stop(pa$prior, " was made at bayesnec ", old$session$bayesnec_sha, call. = FALSE)
      }
    } else {
      pd <- recfit_sbc_prior_draws(cell, dd, cores)
      new <- c(pd, list(cell = cell, prior_type = cell$prior_type,
                        session = part2_session()))
      cmp <- recfit_prior_compare(new, readRDS(stored$prior))
      print(cmp)
      new$stored_compare <- cmp
      part2_save(new, pa$prior)
    }
    stamp("prior", "done", t0)
  } else {
    pd <- readRDS(pa$prior)
    if (!identical(pd$session$bayesnec_sha, sha)) {
      stop(pa$prior, " was made at bayesnec ", pd$session$bayesnec_sha, call. = FALSE)
    }
    for (i in seq(tk$from, tk$to)) {
      t0 <- proc.time()[["elapsed"]]
      status <- recfit_sbc_draw(cell, dd, pd, i, root,
                                sbc2_source_paths(divsens, cell, i)$first, cores)
      stamp(paste("draw", i), status, t0)
      invisible(gc())
    }
  }
}
