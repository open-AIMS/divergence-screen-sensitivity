# Write the task files of hpc/records-run.R: records.txt, every record under
# both prior sets; pilot.txt, the three pilot records (plan section 11); and
# the production files without the pilot records, split by time limit:
# long.txt (3 h) and short.txt (1.5 h).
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
pilot <- c("R38", "R05", "R39")
write_tasks(sc[sc$anon_id %in% pilot, ], "pilot.txt")
print(sc[sc$anon_id %in% pilot, ], row.names = FALSE)
# The estimate from the pilot puts R16 and R21 above 1 h a task and the rest below 45 min.
long <- c("R16", "R21")
prod <- sc[!sc$anon_id %in% pilot, ]
write_tasks(prod[prod$anon_id %in% long, ], "long.txt")
write_tasks(prod[!prod$anon_id %in% long, ], "short.txt")
