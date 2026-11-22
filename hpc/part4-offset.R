# Normalised offset of the Gamma records with a plateau and three observations:
# the offset of log1p(conc / offset) divided by the highest tested concentration.
#
#   Rscript hpc/part4-offset.R <fits directory> <output file> <id> [<id> ...]
args <- commandArgs(trailingOnly = TRUE)
for (f in c("R/rules.R", "R/average.R")) source(f)
suppressPackageStartupMessages(library(bayesnec))
out <- do.call(rbind, lapply(args[-(1:2)], function(id) {
  sc <- reporting_scale(readRDS(file.path(args[1], id, "primary.rds")))
  data.frame(anon_id = id, x_fit = sc$x_fit, offset_n = sc$offset / sc$conc_scale)
}))
print(out)
saveRDS(out, args[2])
