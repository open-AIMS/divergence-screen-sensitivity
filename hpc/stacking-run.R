# Run one line of a stacking task file.
#
#   Rscript hpc/stacking-run.R <task file> <line>
#
# A line is `S scenario from to`: the stacking check of the stored datasets
# `from` to `to` of `scenario` (see stacking_scenarios()). Each set is the
# stored fits of the other equations, read in place from the scenario's source
# directory beside PART3_BASE, with the refit of ecxll5 made under plan
# section 11 (PART3_BASE/../recfit/ecxll5/); nothing read is written. Outputs
# go to PART3_BASE/out/<scenario>/. A dataset whose pipeline has not finished,
# or whose ecxll5 refit is not there, stops the task with an error.
args <- commandArgs(trailingOnly = TRUE)
tasks <- utils::read.table(args[1], col.names = c("route", "name", "from", "to"),
                           stringsAsFactors = FALSE)
tk <- tasks[as.integer(args[2]), ]
root <- Sys.getenv("PART3_BASE")
divsens <- dirname(root)
cores <- as.integer(Sys.getenv("PART2_CORES", "4"))
options(mc.cores = cores)
for (f in c("R/rules.R", "R/average.R", "R/part1_record.R", "R/simulate.R",
            "R/part2_fit.R", "R/part2_summary.R", "R/part2_run.R",
            "R/part2_average.R", "R/part3_sim.R", "R/part3_run.R",
            "R/part4_sim.R", "R/part4_sbc.R", "R/part5_sbc.R", "R/logaxis.R",
            "R/stacking.R")) {
  source(f)
}
design <- part2_read_design("data/part2/design.rds")
suppressPackageStartupMessages(library(bayesnec))
cat("bayesnec", utils::packageDescription("bayesnec")$RemoteSha, "loo",
    as.character(utils::packageVersion("loo")), "\n")
if (tk$route != "S") stop("unknown route ", tk$route)
sc <- stacking_scenarios()
row <- sc[sc$scenario == tk$name, ]
if (nrow(row) != 1L) stop("unknown scenario ", tk$name)
spec <- stacking_spec(design, row)
for (rep in seq(tk$from, tk$to)) {
  t0 <- proc.time()[["elapsed"]]
  status <- stacking_run_rep(row, spec, rep, divsens, root, cores)
  cat(sprintf("=== %s S %s rep %d: %s in %.0f s\n", format(Sys.time(), "%Y-%m-%dT%H:%M:%S"),
              tk$name, rep, status, proc.time()[["elapsed"]] - t0))
  invisible(gc())
}
