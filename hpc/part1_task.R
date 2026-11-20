# Part 1 for one record on the cluster. Called by hpc/run.part1 inside the
# image, from $DIVSENS_BASE, as: Rscript code/hpc/part1_task.R Rxx
id <- commandArgs(trailingOnly = TRUE)[1]
stopifnot(grepl("^R[0-9]{2}$", id))
base <- Sys.getenv("DIVSENS_BASE")
cores <- as.integer(Sys.getenv("DIVSENS_CORES", "4"))
suppressPackageStartupMessages(library(bayesnec))
cat("bayesnec", as.character(utils::packageVersion("bayesnec")), "from",
    find.package("bayesnec"), "\n")
for (f in c("rules.R", "average.R", "part1_record.R")) {
  source(file.path(base, "code", "R", f))
}

paths <- file.path(base, "fits", id, paste0(part1_stages(), ".rds"))
names(paths) <- part1_stages()
paths[!file.exists(paths)] <- NA
if (is.na(paths[["primary"]]) || is.na(paths[["refit"]])) {
  stop("No primary or refit set for ", id, ".")
}

out <- part1_record(id, paths, cores = cores)

# conc_scale goes only to the private directory, never to the outputs fetched
# into the repository.
utils::write.csv(data.frame(anon_id = id, conc_scale = out$conc_scale,
                            x_fit = out$meta$x_fit),
                 file.path(base, "private", "conc_scale", paste0(id, ".csv")),
                 row.names = FALSE)
saveRDS(out$noise, file.path(base, "part1", "noise", paste0(id, ".rds")))
saveRDS(out[c("eq", "avg", "ladder", "necbeta", "meta")],
        file.path(base, "part1", paste0(id, ".rds")))
cat(id, ": ", out$meta$n_fits, " equation fits in ",
    round(out$meta$seconds), " s\n", sep = "")
if (length(out$notes)) cat("warnings:", out$notes, sep = "\n  ")
