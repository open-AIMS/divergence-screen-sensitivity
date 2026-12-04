# Write hpc/betaprior-tasks/beta.txt, the task file of hpc/betaprior-beta.R:
# every betaprior pipeline scenario and each comparator, datasets 1-50.
#
#   Rscript hpc/betaprior-beta-tasks.R
for (f in c("R/simulate.R", "R/rules.R", "R/part2_average.R", "R/part3_sim.R",
            "R/part3_run.R", "R/part2_run.R", "R/part4_sim.R", "R/part4_sbc.R",
            "R/part5_sbc.R", "R/logaxis.R", "R/dense.R", "R/priorset.R", "R/sbc2.R",
            "R/families.R", "R/betaprior.R")) source(f)
design <- part2_read_design("data/part2/design.rds")
sc <- betaprior_scenarios(design)
cmp <- unique(sc[, c("comparator", "comparator_source", "source")])
# `source` names where a comparator's datasets are stored; its fits are under
# priorset/ for the R15 variants and logaxis/ for the geo_r3_p70_log cells.
cmp$fit_source <- ifelse(cmp$comparator_source == "priorset", "priorset", cmp$source)
stopifnot(all(cmp$fit_source %in% c("priorset", "logaxis")))
tasks <- rbind(
  data.frame(name = sc$scenario, source = "betaprior"),
  data.frame(name = cmp$comparator, source = cmp$fit_source)
)
tasks$from <- 1L
tasks$to <- max(sc$n_datasets)
utils::write.table(tasks, "hpc/betaprior-tasks/beta.txt", quote = FALSE, row.names = FALSE,
                   col.names = FALSE)
print(tasks, row.names = FALSE)
