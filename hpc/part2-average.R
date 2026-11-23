# Estimates and rule averages of Part 2 from the stored fits.
#
#   Rscript hpc/part2-average.R <task file> <line> [<line> ...]
#
# Reads the lines of the fitting task files: route A gives each fit's
# estimates and rule verdicts; route B gives the per-equation estimates and the
# model average under each rule, for the primary and refit routes. Outputs go
# to PART2_ROOT/average/<scenario>/rep_NNN.rds.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) stop("usage: part2-average.R <task file> <line> [<line> ...]")
tasks <- utils::read.table(args[1], col.names = c("route", "scenario", "from", "to"),
                           stringsAsFactors = FALSE)
root <- Sys.getenv("PART2_ROOT")
cores <- as.integer(Sys.getenv("PART2_CORES", "4"))
if (!nzchar(root)) stop("set PART2_ROOT")
for (f in c("R/rules.R", "R/average.R", "R/part1_record.R", "R/simulate.R",
            "R/part2_fit.R", "R/part2_summary.R", "R/part2_run.R",
            "R/part2_average.R")) {
  source(f)
}
design <- part2_read_design("data/part2/design.rds")
suppressPackageStartupMessages(library(bayesnec))
cat("bayesnec", utils::packageDescription("bayesnec")$RemoteSha, "loo",
    as.character(utils::packageVersion("loo")), "\n")
for (i in as.integer(args[-1])) {
  tk <- tasks[i, ]
  spec <- part2_scenario(design, tk$scenario)
  for (rep in seq(tk$from, tk$to)) {
    t0 <- proc.time()[["elapsed"]]
    status <- switch(tk$route,
      A = part2_average_a(spec, rep, root, cores),
      B = part2_average_b(spec, rep, root, cores),
      stop("no averaging for route ", tk$route)
    )
    cat(sprintf("=== %s average %s rep %d: %s in %.0f s\n",
                format(Sys.time(), "%Y-%m-%dT%H:%M:%S"), tk$scenario, rep,
                status, proc.time()[["elapsed"]] - t0))
  }
}
