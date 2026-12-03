# Run one line of a betaprior task file.
#
#   Rscript hpc/betaprior-run.R <task file> <line>
#
# A line is `route name from to`. Route S fits datasets `from` to `to` of
# pipeline scenario `name` as Part 3 does, with the derived priors on `beta`,
# stores the weights of every rule's average, and prints whether each dataset
# is identical to the comparator's stored dataset. Route P fixes the prior of
# SBC cell `name` and draws its true values; route C runs SBC draws `from` to
# `to` of that cell, scored as in Part 5; route D runs their second runs, as
# `sbc2_one()` does, into sbc/second/. Outputs go under PART3_BASE. Compiled
# programs go to PART2_STAN_CACHE/<name>, which starts as links to
# PART3_SEED_ROOT/<name>.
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
            "R/dense.R", "R/priorset.R", "R/sbc2.R", "R/families.R", "R/betaprior.R")) {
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

if (tk$route == "S") {
  spec <- betaprior_scenario(design, tk$name)
  prior <- betaprior_scenario_priors(spec, design, root)
  for (rep in seq(tk$from, tk$to)) {
    t0 <- proc.time()[["elapsed"]]
    status <- part3_run_rep(spec, design, rep, root, prior, cores,
                            extra = families_rule_weights)
    match <- priorset_data_match(part3_simulate(spec, design, rep),
                                 priorset_stored_path(divsens, spec, rep))
    stamp(paste("rep", rep), paste0(status, ", data_match ", match), t0)
    invisible(gc())
  }
} else if (tk$route %in% c("P", "C", "D")) {
  cells <- betaprior_sbc_cells()
  cell <- cells[cells$cell == tk$name, ]
  if (nrow(cell) != 1L) stop("unknown cell ", tk$name)
  dd <- betaprior_sbc_design(design, cell)
  prior_path <- file.path(root, "sbc", "priors", paste0(tk$name, ".rds"))
  if (tk$route == "P") {
    t0 <- proc.time()[["elapsed"]]
    # An existing prior file is kept only if this bayesnec made it.
    if (file.exists(prior_path)) {
      made <- readRDS(prior_path)$session$bayesnec_sha
      here <- utils::packageDescription("bayesnec")$RemoteSha
      if (is.null(made) || is.null(here) || !identical(made, here)) {
        stop(prior_path, " was made at bayesnec ", if (is.null(made)) "unknown" else made,
             ", not ", if (is.null(here)) "unknown" else here, "; set it aside first")
      }
    }
    if (!file.exists(prior_path)) {
      pd <- part5_sbc_prior_draws(cell$equation, dd, seed = 9e8 + cell$cell_index,
                                  cores = cores)
      print(pd$prior_summary)
      print(pd$ess)
      part2_save(c(pd, list(cell = cell, prior_type = dd$prior_type,
                            session = part2_session())), prior_path)
    }
    stamp("prior", "done", t0)
  } else {
    pd <- readRDS(prior_path)
    out_dir <- if (tk$route == "C") "out" else "second"
    for (i in seq(tk$from, tk$to)) {
      t0 <- proc.time()[["elapsed"]]
      path <- file.path(root, "sbc", out_dir, tk$name, sprintf("draw_%03d.rds", i))
      if (file.exists(path)) {
        stamp(paste("draw", i), "skipped", t0)
        next
      }
      first <- file.path(root, "sbc", "out", tk$name, sprintf("draw_%03d.rds", i))
      res <- if (tk$route == "C") {
        r <- part5_sbc_one(cell, dd, pd, i, cores)
        r$seeds <- part4_sbc_seeds(cell$cell_index, i)
        r
      } else {
        sbc2_one(cell, dd, pd, i, first, cores)
      }
      res$prior_type <- dd$prior_type
      res$level <- cell$level
      res$seconds <- proc.time()[["elapsed"]] - t0
      res$session <- part2_session()
      part2_save(res, path)
      status <- if (!is.null(res$error)) "fit error" else if (tk$route == "D") {
        paste0("done, data_match ", res$data_match)
      } else {
        "done"
      }
      stamp(paste("draw", i), status, t0)
      rm(res)
      invisible(gc())
    }
  }
} else {
  stop("unknown route ", tk$route)
}
