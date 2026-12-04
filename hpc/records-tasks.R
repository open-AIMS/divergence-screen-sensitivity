# Write the task files of hpc/records-run.R: records.txt, every record under
# both prior sets, and pilot.txt, the three pilot records (plan section 11).
#
#   Rscript hpc/records-tasks.R
source("R/records.R")
sc <- records_scenarios()
write_tasks <- function(d, file) {
  utils::write.table(d[, c("anon_id", "prior_type")], file.path("hpc/records-tasks", file),
                     quote = FALSE, row.names = FALSE, col.names = FALSE)
}
write_tasks(sc, "records.txt")
# One pooled record with a supplied prior on `top`, one binomial, and one
# Gaussian with three observations per concentration.
write_tasks(sc[sc$anon_id %in% c("R38", "R05", "R39"), ], "pilot.txt")
print(sc[sc$anon_id %in% c("R38", "R05", "R39"), ], row.names = FALSE)
