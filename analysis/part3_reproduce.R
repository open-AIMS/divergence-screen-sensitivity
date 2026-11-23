# Check that averaging Part 2's arm B fits again under the eleven rules of
# Part 3 reproduces Part 2's averages for its five rules.
#
#   Rscript analysis/part3_reproduce.R <Part 2 averages> <Part 3 re-averages>
#
# Both directories hold <scenario>/rep_NNN.rds files, as fetched into
# ignore/part2/armB/average and ignore/part3/armB_rules. Prints, for the
# datasets present in both, the largest absolute difference in any summary of
# the five shared rules and of the per-equation tables, and writes the result
# to data/part3/reproduce.rds.
args <- commandArgs(trailingOnly = TRUE)
old_dir <- args[1]
new_dir <- args[2]
files <- list.files(new_dir, pattern = "^rep_[0-9]+\\.rds$", recursive = TRUE)
files <- files[file.exists(file.path(old_dir, files))]
rules5 <- c("none", "p0250", "p0125", "p0100", "zero")
num_diff <- function(a, b) {
  cols <- intersect(names(a)[vapply(a, is.numeric, logical(1))], names(b))
  if (!length(cols)) return(0)
  d <- abs(as.matrix(a[, cols]) - as.matrix(b[, cols]))
  d[is.na(d) & is.na(as.matrix(a[, cols])) & is.na(as.matrix(b[, cols]))] <- 0
  max(d, na.rm = FALSE)
}
res <- do.call(rbind, lapply(files, function(f) {
  o <- readRDS(file.path(old_dir, f))
  n <- readRDS(file.path(new_dir, f))
  key <- function(d) paste(d$route, d$rule)
  na <- n$avg[n$avg$rule %in% rules5, ]
  na <- na[match(key(o$avg), key(na)), names(o$avg)]
  ekey <- function(d) paste(d$route, d$model)
  ne <- n$eq[match(ekey(o$eq), ekey(n$eq)), intersect(names(o$eq), names(n$eq))]
  data.frame(file = f,
             avg_max_diff = num_diff(o$avg, na),
             eq_max_diff = num_diff(o$eq[, names(ne)], ne),
             same_dropped = identical(o$avg$models_dropped, na$models_dropped),
             stringsAsFactors = FALSE)
}))
print(res)
cat("datasets compared:", nrow(res), " largest difference:",
    max(c(res$avg_max_diff, res$eq_max_diff)), "\n")
saveRDS(res, "data/part3/reproduce.rds")
