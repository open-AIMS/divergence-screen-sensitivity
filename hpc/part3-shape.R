# Residual shape of the Gamma records with a plateau, from the HPC fit snapshot.
#
#   Rscript hpc/part3-shape.R <fits directory> <output file> <id> [<id> ...]
args <- commandArgs(trailingOnly = TRUE)
for (f in c("R/rules.R", "R/average.R", "R/part3_designs.R")) source(f)
suppressPackageStartupMessages(library(bayesnec))
out <- do.call(rbind, lapply(args[-(1:2)], function(id) {
  part3_record_shape(id, file.path(args[1], id, "primary.rds"))
}))
print(out)
saveRDS(out, args[2])
