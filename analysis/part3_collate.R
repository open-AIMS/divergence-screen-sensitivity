# Collate the Part 3 outputs into the tables the report reads.
#
#   Rscript analysis/part3_collate.R [<fetched directory> [<output file>]] [--partial]
#
# Reads the files fetched by `hpc/part3-hpc.sh fetch` (by default into
# ignore/part3/): out/<scenario>/rep_NNN.rds for the Part 3 scenarios and
# armB_rules/<scenario>/rep_NNN.rds for Part 2's arm B averaged again under the
# eleven rules. Writes data/part3/part3_tables.rds, a list of `scenarios` (with
# truths), `avg` (one row per dataset, route and rule), `eq` (one row per
# dataset, route and equation), `fits` (per dataset: equations fitted and
# refitted, run times) and `meta`. Concentrations are on the normalised scale.
# Stops if an output differs from the current scenario definitions or was
# fitted at another bayesnec commit, or if a scenario lacks datasets
# (R/guard.R).
# `--partial` (pilots only) reports incomplete cells instead of stopping.
args <- commandArgs(trailingOnly = TRUE)
partial <- "--partial" %in% args
args <- args[args != "--partial"]
src <- if (length(args)) args[1] else "ignore/part3"
dest <- if (length(args) >= 2) args[2] else "data/part3/part3_tables.rds"
for (f in c("R/simulate.R", "R/rules.R", "R/part2_average.R", "R/part3_sim.R",
            "R/guard.R")) {
  source(f)
}
design <- part2_read_design("data/part2/design.rds")

truths <- function(sc, getter) {
  t <- t(vapply(sc$scenario, function(s) part2_truth_all(getter(s)), numeric(4)))
  colnames(t) <- paste0("truth_", colnames(t))
  cbind(sc, as.data.frame(t), row.names = NULL)
}
p3 <- truths(part3_scenarios(design), function(s) part3_scenario(design, s))
p2 <- part2_scenarios(design)
p2 <- p2[p2$arm == "B", ]
p2 <- data.frame(scenario = p2$scenario, cell = "R15_r2_p70",
                 truth_model = p2$truth_model, levels = "R15", n_rep = 2L,
                 plateau = "0.70", group = 0L, top = p2$top, bot = p2$bot,
                 beta = p2$beta, nec = p2$nec, ec50 = p2$ec50, sigma = p2$sigma,
                 prior_type = "regularizing", index = p2$index, arm = "B",
                 family = "gaussian", shape = NA_real_, stringsAsFactors = FALSE)
p2 <- truths(p2, function(s) part2_scenario(design, s))
scenarios <- rbind(p2, p3[, names(p2)])

read_all <- function(dir) {
  files <- list.files(dir, pattern = "^rep_[0-9]+\\.rds$", recursive = TRUE,
                      full.names = TRUE)
  lapply(files, readRDS)
}
tag <- function(x, d) {
  if (is.null(d) || !nrow(d)) return(NULL)
  cbind(scenario = x$scenario, rep = x$rep, d, stringsAsFactors = FALSE)
}
new <- read_all(file.path(src, "out"))
old <- read_all(file.path(src, "armB_rules"))
all <- c(old, new)
guard_outputs(new, scenarios, function(s, rep) part3_simulate(s, design, rep),
              label = "Part 3 outputs")
guard_outputs(old, scenarios, label = "Part 2 arm B averaged again")
guard_commit(all, guard_allowed_commits(stored = TRUE), "Part 3 outputs")
guard_complete(vapply(new, `[[`, "", "scenario"), vapply(new, `[[`, 1, "rep"),
               stats::setNames(rep(50L, nrow(p3)), p3$scenario), partial, "Part 3 datasets")
guard_complete(vapply(old, `[[`, "", "scenario"), vapply(old, `[[`, 1, "rep"),
               c(B_T1 = 100L, B_T2 = 100L), partial, "Part 2 arm B averaged again")

avg <- dplyr::bind_rows(lapply(all, function(x) tag(x, x$avg)))
eq <- dplyr::bind_rows(lapply(all, function(x) tag(x, x$eq)))
guard_avg_seeds(avg, scenarios, "Part 3 averages")
guard_rules(eq, label = "Part 3 verdicts")
decline <- c("nec3param", "nec4param", "neclin", "ecxlin", "ecxexp", "ecxsigm",
             "ecx4param", "ecxwb1", "ecxwb2", "ecxwb1p3", "ecxwb2p3", "ecxll5",
             "ecxll4", "ecxll3", "ecxflat")
fits <- dplyr::bind_rows(lapply(new, function(x) {
  data.frame(scenario = x$scenario, rep = x$rep,
             n_fitted = nrow(x$diag_primary),
             not_fitted = paste(setdiff(decline, x$diag_primary$model), collapse = ","),
             n_refitted = length(x$refitted),
             n_refit_errors = length(x$refit_errors),
             fit_s = x$timing$fit_s, refit_s = x$timing$refit_s,
             average_s = x$timing$average_s,
             new_programs = x$timing$new_programs, stringsAsFactors = FALSE)
}))
sessions <- lapply(all, `[[`, "session")
meta <- list(
  n_new = length(new), n_old = length(old),
  bayesnec_sha = unique(vapply(sessions, function(s) {
    if (is.null(s$bayesnec_sha)) NA_character_ else s$bayesnec_sha
  }, "")),
  provenance = unique(unlist(lapply(sessions, function(s) {
    grep("^compendium_commit", s$provenance, value = TRUE)
  }))),
  rules = part3_rules()
)
out <- list(scenarios = scenarios, avg = avg, eq = eq, fits = fits, meta = meta)
saveRDS(out, dest)
cat("datasets: new", length(new), " arm B", length(old), "; averages", nrow(avg),
    "; equations", nrow(eq), "\n")
print(table(avg$scenario[avg$rule == "none" & avg$route == "primary"]))
