# Checks of the record refits (plan section 11).
#
#   Rscript analysis/records_check.R [<tables file>]
#
# Reads the collated refits (default data/records/records_tables.rds; the
# pilot's from ignore/) and the reanalysis's fits as Part 1 tabulated them
# (data/part1/Rxx.rds). Prints the cost of each refit, the equations attempted
# against those stored, the prior entries that differ from the stored fit's,
# and, under the record's own prior set, each equation's estimates and the
# unscreened average against Part 1's, where the two should differ mainly
# through `ecxll5`. Concentrations are on the normalised scale throughout.
args <- commandArgs(trailingOnly = TRUE)
path <- if (length(args)) args[1] else "data/records/records_tables.rds"
x <- readRDS(path)
runs <- x$runs
options(width = 150)

cat("1. Cost of each refit (seconds; task time is fit + refit + average)\n")
runs$task_s <- runs$fit_s + runs$refit_s + runs$average_s
print(runs[, c("anon_id", "prior_type", "n_attempted", "failed", "n_refitted",
               "refit_errors", "fit_s", "refit_s", "average_s", "task_s",
               "new_programs")], row.names = FALSE, digits = 4)
cat("task-hours in all:", round(sum(runs$task_s) / 3600, 2), "\n")

cat("\n2. Equations attempted against those of the stored fit\n")
print(runs[, c("anon_id", "prior_type", "n_stored", "stored_failed", "n_attempted",
               "not_stored", "not_attempted", "failed", "n_substitutions",
               "supplied", "asymptote_observed")], row.names = FALSE)

cat("\n3. Prior entries differing from the stored fit's\n")
pr <- x$priors
# aggregate() drops rows with NA; an equation absent from the stored fit has NA here.
pr$differ_stored[is.na(pr$differ_stored)] <- "(not in the stored fit)"
pr$same_set <- runs$same_set[match(paste(pr$anon_id, pr$prior_type),
                                   paste(runs$anon_id, runs$prior_type))]
agg <- stats::aggregate(model ~ anon_id + prior_type + same_set + differ_stored,
                        data = pr, FUN = length)
names(agg)[names(agg) == "model"] <- "n_equations"
print(agg[order(agg$anon_id, agg$prior_type), ], row.names = FALSE)

# Part 1, for the records in the tables.
ids <- unique(runs$anon_id)
p1 <- lapply(file.path("data/part1", paste0(ids, ".rds")), readRDS)
p1_eq <- dplyr::bind_rows(lapply(p1, `[[`, "eq"))
p1_avg <- dplyr::bind_rows(lapply(p1, `[[`, "avg"))
own <- runs[runs$same_set, c("anon_id", "prior_type")]

cat("\n4. Each equation under the record's own set, primary route: refit / Part 1\n")
est <- c("ne_q50", "ec10_q50", "ec50_q50")
new_eq <- merge(x$eq[x$eq$route == "primary", ], own)
m <- merge(new_eq[, c("anon_id", "model", "n_div", "wi_full", est)],
           p1_eq[p1_eq$route == "primary", c("anon_id", "model", "n_div", "wi_full", est)],
           by = c("anon_id", "model"), all = TRUE, suffixes = c("_new", "_p1"))
for (e in est) m[[paste0("ratio_", e)]] <- m[[paste0(e, "_new")]] / m[[paste0(e, "_p1")]]
show <- c("anon_id", "model", "n_div_new", "n_div_p1", "wi_full_new", "wi_full_p1",
          paste0("ratio_", est))
print(m[, show], row.names = FALSE, digits = 3)
r <- abs(log(as.matrix(m[!is.na(m$ratio_ec10_q50), paste0("ratio_", est)])))
grp <- ifelse(m$model[!is.na(m$ratio_ec10_q50)] == "ecxll5", "ecxll5", "other")
cat("\nmedian and largest |log ratio| by group\n")
print(do.call(rbind, lapply(split(as.data.frame(r), grp), function(d) {
  c(median = apply(d, 2, stats::median, na.rm = TRUE), max = apply(d, 2, max, na.rm = TRUE))
})), digits = 3)

cat("\n5. Unscreened average (rule none) under the record's own set: refit / Part 1\n")
cat("The averaging seeds differ. On the refit route the refits refit each equation failing\n",
    "0.125% with adapt_delta 0.99; Part 1 takes the reanalysis's own refit stages.\n", sep = "")
est_avg <- c("ne_q50", "ec10_q50", "ec50_q50")
new_avg <- merge(x$avg[x$avg$rule == "none", ], own)
# An average of fewer passing equations can differ for that reason alone.
keep <- c("anon_id", "route", "status", "n_pass", est_avg)
ma <- merge(new_avg[, keep], p1_avg[p1_avg$rule == "none", keep],
            by = c("anon_id", "route"), suffixes = c("_new", "_p1"))
for (e in est_avg) ma[[paste0("ratio_", e)]] <- ma[[paste0(e, "_new")]] / ma[[paste0(e, "_p1")]]
print(ma[, c("anon_id", "route", "status_new", "status_p1", "n_pass_new", "n_pass_p1",
             paste0("ratio_", est_avg))], row.names = FALSE, digits = 3)
