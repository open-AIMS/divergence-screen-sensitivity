# Collate the stacking check.
#
#   Rscript analysis/stacking_collate.R [<fetched directory> [<output file>]] [--partial]
#
# Reads the files fetched by `PART_DIR=stacking hpc/part3-hpc.sh fetch` (by
# default into ignore/stacking/): out/<scenario>/rep_NNN.rds. Writes (by
# default) data/stacking/stacking_tables.rds, a list of
# - `scenarios`: the four stored scenarios, with their truths;
# - `eq`: one row per dataset, route and equation: diagnostics, the stored
#   pseudo-BMA weight (`wi_pbma`), the stacking weight over the full set
#   (`wi_stack`), whether it has a lower asymptote, and its verdict under
#   each rule;
# - `avg`: one row per dataset, route, weighting method and rule, as the
#   `avg` tables of Parts 3 and 4, with `w_lower`, the weight the average
#   gives to the six lower-asymptote equations; stacking rows record their
#   draw-index seed;
# - `repro`: the pseudo-BMA rows against the pipeline's own averages, where
#   those are collated (data/part3 for R15_r2_p70, data/logaxis for
#   geo_r3_p70_log);
# - `meta`.
# Every table has a `prior_type` column. Stops if an output differs from the
# current definitions or was not made at the production bayesnec commit, or
# if a scenario lacks datasets (R/guard.R). `--partial` (pilots only) reports
# incomplete scenarios instead of stopping.
args <- commandArgs(trailingOnly = TRUE)
partial <- "--partial" %in% args
args <- args[args != "--partial"]
src <- if (length(args) >= 1) args[1] else "ignore/stacking"
dest <- if (length(args) >= 2) args[2] else "data/stacking/stacking_tables.rds"
for (f in c("R/simulate.R", "R/rules.R", "R/part2_average.R", "R/part3_sim.R",
            "R/part4_sim.R", "R/part4_sbc.R", "R/part5_sbc.R", "R/logaxis.R",
            "R/dense.R", "R/priorset.R", "R/stacking.R", "R/guard.R")) {
  source(f)
}
design <- part2_read_design("data/part2/design.rds")
sc <- stacking_scenarios()
tr <- t(vapply(seq_len(nrow(sc)), function(k) {
  part2_truth_all(stacking_spec(design, sc[k, ]))
}, numeric(4)))
colnames(tr) <- paste0("truth_", colnames(tr))
scenarios <- cbind(sc, index = vapply(seq_len(nrow(sc)), function(k) {
  as.integer(stacking_spec(design, sc[k, ])$index)
}, integer(1)), as.data.frame(tr))
files <- list.files(file.path(src, "out"), "^rep_[0-9]+\\.rds$", recursive = TRUE,
                    full.names = TRUE)
res <- lapply(files, readRDS)
guard_outputs(res, scenarios, truth = function(def) part2_truth_all(stacking_spec(design, def)),
              label = "stacking outputs")
tag <- function(o, d) cbind(scenario = o$scenario, rep = o$rep, d, stringsAsFactors = FALSE)
eq <- dplyr::bind_rows(lapply(res, function(o) tag(o, o$eq)))
avg <- dplyr::bind_rows(lapply(res, function(o) tag(o, o$avg)))
guard_avg_seeds(avg, scenarios, "stacking averages")
guard_commit(res, guard_allowed_commits(), "stacking outputs")
guard_complete(vapply(res, `[[`, "", "scenario"), vapply(res, `[[`, 1, "rep"),
               stats::setNames(rep(50L, nrow(scenarios)), scenarios$scenario), partial,
               "stacking datasets")
guard_rules(eq, label = "stacking verdicts")

# The pseudo-BMA rows repeat the pipeline's averages with the same seeds.
keys <- c("scenario", "rep", "route", "rule")
cols <- c("weight_removed", "ne_q50", "ec10_q50", "ec50_q50", "ec50r_q50", "draw_seed")
pipe <- dplyr::bind_rows(lapply(c("data/part3/part3_tables.rds",
                                  "data/logaxis/logaxis_tables.rds"), function(f) {
  if (!file.exists(f)) return(NULL)
  a <- read_collated(f, design)$avg
  a[a$scenario %in% sc$scenario, c(keys, cols)]
}))
repro <- if (nrow(pipe)) {
  mine <- avg[avg$method == "pseudobma", c(keys, cols)]
  m <- dplyr::inner_join(mine, pipe, by = keys, suffix = c("", "_pipe"))
  data.frame(scenario = m$scenario, rep = m$rep, route = m$route, rule = m$rule,
             max_abs_diff = apply(abs(as.matrix(m[, cols]) -
                                        as.matrix(m[, paste0(cols, "_pipe")])), 1,
                                  max, na.rm = TRUE))
} else {
  NULL
}

sessions <- lapply(res, `[[`, "session")
meta <- list(
  n_datasets = length(res), lower = stacking_lower, rules = part3_rules(),
  seconds = vapply(res, `[[`, numeric(1), "seconds"),
  bayesnec_sha = unique(vapply(sessions, function(s) {
    if (is.null(s$bayesnec_sha)) NA_character_ else s$bayesnec_sha
  }, "")),
  provenance = unique(unlist(lapply(sessions, function(s) {
    grep("^compendium_commit", s$provenance, value = TRUE)
  }))),
  hosts = table(vapply(sessions, function(s) s$host, ""))
)
dir.create(dirname(dest), recursive = TRUE, showWarnings = FALSE)
saveRDS(add_prior_type(list(scenarios = scenarios, eq = eq, avg = avg, repro = repro,
                            meta = meta), design),
        dest)
cat("datasets:", length(res), "\n")
print(table(avg$scenario[avg$method == "stacking" & avg$rule == "none" &
                           avg$route == "primary"]))
if (!is.null(repro)) {
  cat("pseudo-BMA rows compared with the pipeline:", nrow(repro), " largest difference",
      signif(max(repro$max_abs_diff), 3), "\n")
}
