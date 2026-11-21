# Design table of the 51 reanalysis records, from the HPC fit snapshot.
#
#   Rscript hpc/part3-designs.R <fits directory> <output file>
args <- commandArgs(trailingOnly = TRUE)
for (f in c("R/rules.R", "R/average.R", "R/part3_designs.R")) source(f)
suppressPackageStartupMessages(library(bayesnec))
ids <- sort(list.files(args[1], pattern = "^R[0-9]{2}$"))
rows <- list(); lv <- list()
for (id in ids) {
  path <- file.path(args[1], id, "primary.rds")
  rows[[id]] <- part3_design_row(id, path)
  lv[[id]] <- part3_design_levels(id, path)
  cat(id, "done\n")
}
saveRDS(list(designs = do.call(rbind, rows), levels = do.call(rbind, lv)), args[2])
