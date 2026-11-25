# Collate the log-axis outputs into the tables of Parts 3 to 5.
#
#   Rscript analysis/logaxis_collate.R [<fetched directory> [<output file>]] [--partial]
#
# Reads the files fetched by `PART_DIR=logaxis hpc/part3-hpc.sh fetch` (by
# default into ignore/logaxis/): out/<scenario>/rep_NNN.rds,
# sbc/priors/<cell>.rds and sbc/out/<cell>/draw_NNN.rds. Writes (by default)
# data/logaxis/logaxis_tables.rds, a list of
# - `designs`: the axis and offset of every simulated design and where its
#   results are kept (`logaxis_designs()`);
# - `scenarios` (with truths), `avg`, `eq` and `fits`: the pipeline cells, as
#   in Parts 3 and 4;
# - `sbc_cells`, `sbc_draws`, `sbc_diag`, `sbc_ranks` and `sbc_nsec`: the SBC
#   cells, as in Part 5;
# - `meta`.
# Estimates, truths and the `nec` and `ec50` ranks are on the concentration
# scale. Every table of fits has a `prior_type` column. The thinned SBC draws
# go to the git-ignored <fetched directory>/logaxis_thin.rds. Stops if an
# output differs from the current definitions or was fitted at another
# bayesnec commit, or if a cell lacks datasets or draws (R/guard.R);
# rebuilding the SBC priors needs bayesnec.
# `--partial` (pilots only) reports incomplete cells instead of stopping.
args <- commandArgs(trailingOnly = TRUE)
partial <- "--partial" %in% args
args <- args[args != "--partial"]
src <- if (length(args) >= 1) args[1] else "ignore/logaxis"
dest <- if (length(args) >= 2) args[2] else "data/logaxis/logaxis_tables.rds"
for (f in c("R/simulate.R", "R/rules.R", "R/part2_average.R", "R/part3_sim.R",
            "R/part4_sim.R", "R/part4_sbc.R", "R/part4_score.R", "R/part5_sbc.R",
            "R/logaxis.R", "R/dense.R", "R/priorset.R", "R/guard.R")) {
  source(f)
}
design <- part2_read_design("data/part2/design.rds")
read_all <- function(dir, pattern) {
  files <- list.files(dir, pattern = pattern, recursive = TRUE, full.names = TRUE)
  lapply(files, readRDS)
}

# Pipeline
sc <- logaxis_scenarios(design)
tr <- t(vapply(sc$scenario, function(s) part2_truth_all(logaxis_scenario(design, s)),
               numeric(4)))
colnames(tr) <- paste0("truth_", colnames(tr))
scenarios <- cbind(sc, as.data.frame(tr), row.names = NULL)
new <- read_all(file.path(src, "out"), "^rep_[0-9]+\\.rds$")
guard_outputs(new, scenarios, function(s, rep) part3_simulate(s, design, rep),
              label = "log-axis pipeline outputs")
guard_commit(new, guard_allowed_commits(stored = TRUE), "log-axis pipeline outputs")
guard_complete(vapply(new, `[[`, "", "scenario"), vapply(new, `[[`, 1, "rep"),
               stats::setNames(rep(50L, nrow(sc)), sc$scenario), partial,
               "log-axis datasets")
tag2 <- function(x, d) {
  if (is.null(d) || !nrow(d)) return(NULL)
  cbind(scenario = x$scenario, rep = x$rep, d, stringsAsFactors = FALSE)
}
avg <- dplyr::bind_rows(lapply(new, function(x) tag2(x, x$avg)))
eq <- dplyr::bind_rows(lapply(new, function(x) tag2(x, x$eq)))
guard_avg_seeds(avg, scenarios, "log-axis averages")
guard_rules(eq, label = "log-axis verdicts")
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

# SBC
cells <- logaxis_sbc_cells()
# The refitted ecxll5 cells are collated in data/recfit/ once guard_ecxll5_refitted is set.
cells <- cells[!cells$cell %in% guard_ecxll5_dropped(cells$cell), ]
dds <- lapply(stats::setNames(seq_len(nrow(cells)), cells$cell),
              function(k) logaxis_sbc_design(design, cells[k, ]))
pri <- guard_drop_ecxll5(read_all(file.path(src, "sbc", "priors"), "\\.rds$"),
                         "log-axis SBC prior files")
sbc_cells <- dplyr::bind_rows(lapply(pri, function(p) {
  ps <- p$prior_summary[p$prior_summary$source == "user", ]
  data.frame(cell = p$cell$cell, equation = p$cell$equation, design = p$cell$design,
             priors = paste0(ifelse(nzchar(ps$nlpar), ps$nlpar, ps$class), " ~ ",
                             ps$prior, ifelse(nzchar(ps$ub), paste0(" [", ps$lb, ", ",
                                                                   ps$ub, "]"), ""),
                             collapse = "; "),
             n_params = nrow(ps), n_user = sum(p$prior_summary$source == "user"),
             min_prior_ess = min(p$ess), stringsAsFactors = FALSE)
}))
if (nrow(sbc_cells)) {
  sbc_cells <- dplyr::left_join(
    sbc_cells, cells[, c("cell", "family", "scale", "trials", "cell_index")], by = "cell"
  )
  sbc_cells$offset <- vapply(sbc_cells$cell, function(cl) dds[[cl]]$offset, numeric(1))
}
draws <- guard_drop_ecxll5(read_all(file.path(src, "sbc", "out"), "^draw_[0-9]+\\.rds$"),
                           "log-axis SBC outputs")
guard_sbc(draws, merge(cells, sbc_cell_prior_types(design), by = "cell"), pri,
          function(row) logaxis_sbc_design(design, row), label = "log-axis SBC outputs")
guard_commit(draws, guard_allowed_commits(stored = TRUE), "log-axis SBC outputs",
             ecxll5_cells = cells$cell[cells$equation == "ecxll5"])
guard_commit(pri, guard_allowed_commits(stored = TRUE), "log-axis SBC prior files",
             ecxll5_cells = cells$cell[cells$equation == "ecxll5"])
guard_complete(vapply(draws, `[[`, "", "cell"), vapply(draws, `[[`, 1, "i"),
               stats::setNames(rep(500L, nrow(cells)), cells$cell), partial,
               "log-axis SBC draws")
sbc_draws <- dplyr::bind_rows(lapply(draws, function(o) {
  th <- as.list(o$theta)
  names(th) <- sub("^b_(.*)_Intercept$", "\\1", names(th))
  cbind(data.frame(cell = o$cell, equation = o$equation, design = o$design,
                   family = o$family, scale = o$scale, trials = o$trials,
                   i = o$i, flat = o$flags[["flat"]], rising = o$flags[["rising"]],
                   fit_error = !is.null(o$error),
                   refit_error = !is.null(o$refit_error), seconds = o$seconds,
                   step_share = part4_step_share(o$data, dds[[o$cell]]$conc),
                   stringsAsFactors = FALSE),
        as.data.frame(th))
}))
tag <- function(o, d) {
  if (is.null(d) || !NROW(d)) return(NULL)
  cbind(cell = o$cell, equation = o$equation, design = o$design, i = o$i,
        as.data.frame(d), stringsAsFactors = FALSE)
}
sbc_diag <- dplyr::bind_rows(lapply(draws, function(o) tag(o, o$diag)))
sbc_ranks <- dplyr::bind_rows(lapply(draws, function(o) tag(o, o$ranks)))
sbc_nsec <- dplyr::bind_rows(lapply(draws, function(o) {
  if (is.null(o$nsec_ref)) return(NULL)
  tag(o, data.frame(route = names(o$nsec_ref), nsec_ref = unname(o$nsec_ref),
                    o$nsec_check, row.names = NULL))
}))
thin <- dplyr::bind_rows(lapply(draws, function(o) {
  if (is.null(o$thin)) return(NULL)
  dplyr::bind_rows(lapply(names(o$thin), function(r) {
    tag(o, cbind(route = r, j = seq_len(nrow(o$thin[[r]])), o$thin[[r]]))
  }))
}))

sessions <- c(lapply(draws, `[[`, "session"), lapply(new, `[[`, "session"))
meta <- list(
  n_sbc = length(draws), n_pipe = length(new),
  bayesnec_sha = unique(vapply(sessions, function(s) {
    if (is.null(s$bayesnec_sha)) NA_character_ else s$bayesnec_sha
  }, "")),
  provenance = unique(unlist(lapply(sessions, function(s) {
    grep("^compendium_commit", s$provenance, value = TRUE)
  }))),
  hosts = table(vapply(sessions, function(s) s$host, "")),
  sigma_prior = part4_sigma_prior, L = part4_sbc_L, rules = part3_rules()
)
dir.create(dirname(dest), recursive = TRUE, showWarnings = FALSE)
saveRDS(add_prior_type(list(designs = logaxis_designs(design), scenarios = scenarios,
                            avg = avg, eq = eq, fits = fits, sbc_cells = sbc_cells,
                            sbc_draws = sbc_draws, sbc_diag = sbc_diag,
                            sbc_ranks = sbc_ranks, sbc_nsec = sbc_nsec, meta = meta),
                       design),
        dest)
saveRDS(thin, file.path(src, "logaxis_thin.rds"))
cat("pipeline datasets:", length(new), " SBC draws:", nrow(sbc_draws),
    " SBC fit errors:", sum(sbc_draws$fit_error), "\n")
print(table(avg$scenario[avg$rule == "none" & avg$route == "primary"]))
print(table(sbc_draws$cell))
if (nrow(sbc_nsec)) {
  cat("NSEC check: fits", nrow(sbc_nsec), " with any mismatch",
      sum(sbc_nsec$mismatch > 0), " largest difference",
      signif(max(sbc_nsec$max_diff), 3), "\n")
}
