# Collate the Part 4 outputs into the tables the report reads.
#
#   Rscript analysis/part4_collate.R [<fetched directory> [<output file>]] [--partial]
#
# Reads the files fetched by `PART_DIR=part4 hpc/part3-hpc.sh fetch` (by default
# into ignore/part4/): sbc/priors/<cell>.rds, sbc/out/<cell>/draw_NNN.rds and
# out/<scenario>/rep_NNN.rds. Writes data/part4/part4_tables.rds, a list of
# `sbc_cells` (cells with their priors and prior ESS), `sbc_draws` (one row per
# draw: true values, flags, fit errors, the step share of its data),
# `sbc_diag` (one row per draw and route: sampler diagnostics), `sbc_ranks`
# (one row per draw, route and quantity), `scenarios`, `avg`, `eq`, `fits` (the
# pipeline designs, as in Part 3) and `meta`. Concentrations are on the normalised scale.
# Stops if an output differs from the current definitions or was fitted at
# another bayesnec commit, or if a cell lacks draws or datasets (R/guard.R);
# rebuilding the SBC priors needs bayesnec.
# `--partial` (pilots only) reports incomplete cells instead of stopping.
args <- commandArgs(trailingOnly = TRUE)
partial <- "--partial" %in% args
args <- args[args != "--partial"]
src <- if (length(args)) args[1] else "ignore/part4"
dest <- if (length(args) >= 2) args[2] else "data/part4/part4_tables.rds"
for (f in c("R/simulate.R", "R/rules.R", "R/part2_average.R", "R/part3_sim.R",
            "R/part2_fit.R", "R/part4_sim.R", "R/part4_sbc.R", "R/part4_score.R",
            "R/part5_sbc.R", "R/guard.R")) {
  source(f)
}
design <- part2_read_design("data/part2/design.rds")
read_all <- function(dir, pattern) {
  files <- list.files(dir, pattern = pattern, recursive = TRUE, full.names = TRUE)
  lapply(files, readRDS)
}

# SBC
cells <- part4_sbc_cells()
# The refitted ecxll5 cell is collated in data/recfit/ once guard_ecxll5_refitted is set.
cells <- cells[!cells$cell %in% guard_ecxll5_dropped(cells$cell), ]
conc <- lapply(stats::setNames(part4_sbc_designs, part4_sbc_designs),
               function(id) part4_sbc_design(design, id)$conc)
pri <- guard_drop_ecxll5(read_all(file.path(src, "sbc", "priors"), "\\.rds$"),
                         "Part 4 SBC prior files")
sbc_cells <- dplyr::bind_rows(lapply(pri, function(p) {
  ps <- p$prior_summary[p$prior_summary$source == "user", ]
  data.frame(cell = p$cell$cell, equation = p$cell$equation, design = p$cell$design,
             priors = paste0(ifelse(nzchar(ps$nlpar), ps$nlpar, ps$class), " ~ ",
                             ps$prior, ifelse(nzchar(ps$ub), paste0(" [", ps$lb, ", ",
                                                                   ps$ub, "]"), ""),
                             collapse = "; "),
             min_prior_ess = min(p$ess), stringsAsFactors = FALSE)
}))
draws <- guard_drop_ecxll5(read_all(file.path(src, "sbc", "out"), "^draw_[0-9]+\\.rds$"),
                           "Part 4 SBC outputs")
cells$prior_type <- vapply(cells$design, function(d) part4_sbc_design(design, d)$prior_type, "")
guard_sbc(draws, cells, pri, function(row) {
  part5_sbc_design(design, list(family = "gaussian", design = row$design))
}, label = "Part 4 SBC outputs")
guard_commit(draws, guard_allowed_commits(stored = TRUE), "Part 4 SBC outputs",
             ecxll5_cells = cells$cell[cells$equation == "ecxll5"])
guard_complete(vapply(draws, `[[`, "", "cell"), vapply(draws, `[[`, 1, "i"),
               stats::setNames(rep(500L, nrow(cells)), cells$cell), partial, "Part 4 SBC draws")
sbc_draws <- dplyr::bind_rows(lapply(draws, function(o) {
  th <- as.list(o$theta)
  names(th) <- sub("^b_(.*)_Intercept$", "\\1", names(th))
  cbind(data.frame(cell = o$cell, equation = o$equation, design = o$design,
                   i = o$i, flat = o$flags[["flat"]], rising = o$flags[["rising"]],
                   fit_error = !is.null(o$error),
                   refit_error = !is.null(o$refit_error), seconds = o$seconds,
                   step_share = part4_step_share(o$data, conc[[o$design]]),
                   stringsAsFactors = FALSE),
        as.data.frame(th))
}))
tag <- function(o, d) {
  if (is.null(d) || !nrow(d)) return(NULL)
  cbind(cell = o$cell, equation = o$equation, design = o$design, i = o$i, d,
        stringsAsFactors = FALSE)
}
sbc_diag <- dplyr::bind_rows(lapply(draws, function(o) tag(o, o$diag)))
sbc_ranks <- dplyr::bind_rows(lapply(draws, function(o) tag(o, o$ranks)))

# Pipeline designs
sc <- part4_scenarios(design)
t <- t(vapply(sc$scenario, function(s) part2_truth_all(part4_scenario(design, s)),
              numeric(4)))
colnames(t) <- paste0("truth_", colnames(t))
scenarios <- cbind(sc, as.data.frame(t), row.names = NULL)
new <- read_all(file.path(src, "out"), "^rep_[0-9]+\\.rds$")
guard_outputs(new, scenarios, function(s, rep) part3_simulate(s, design, rep),
              label = "Part 4 pipeline outputs")
guard_commit(new, guard_allowed_commits(stored = TRUE), "Part 4 pipeline outputs")
guard_complete(vapply(new, `[[`, "", "scenario"), vapply(new, `[[`, 1, "rep"),
               stats::setNames(rep(50L, nrow(sc)), sc$scenario), partial, "Part 4 datasets")
tag2 <- function(x, d) {
  if (is.null(d) || !nrow(d)) return(NULL)
  cbind(scenario = x$scenario, rep = x$rep, d, stringsAsFactors = FALSE)
}
avg <- dplyr::bind_rows(lapply(new, function(x) tag2(x, x$avg)))
eq <- dplyr::bind_rows(lapply(new, function(x) tag2(x, x$eq)))
guard_avg_seeds(avg, scenarios, "Part 4 averages")
guard_rules(eq, label = "Part 4 verdicts")
fits <- dplyr::bind_rows(lapply(new, function(x) {
  data.frame(scenario = x$scenario, rep = x$rep,
             n_fitted = nrow(x$diag_primary),
             not_fitted = paste(setdiff(c("nec3param", "nec4param", "neclin",
                                          "ecxlin", "ecxexp", "ecxsigm", "ecx4param",
                                          "ecxwb1", "ecxwb2", "ecxwb1p3", "ecxwb2p3",
                                          "ecxll5", "ecxll4", "ecxll3", "ecxflat"),
                                        x$diag_primary$model), collapse = ","),
             n_refitted = length(x$refitted), fit_s = x$timing$fit_s,
             refit_s = x$timing$refit_s, average_s = x$timing$average_s,
             new_programs = x$timing$new_programs, stringsAsFactors = FALSE)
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
  sigma_prior = part4_sigma_prior, L = part4_sbc_L, rules = part3_rules()
)
dir.create(dirname(dest), recursive = TRUE, showWarnings = FALSE)
saveRDS(list(sbc_cells = sbc_cells, sbc_draws = sbc_draws, sbc_diag = sbc_diag,
             sbc_ranks = sbc_ranks, scenarios = scenarios, avg = avg, eq = eq,
             fits = fits, meta = meta),
        dest)
cat("SBC draws:", nrow(sbc_draws), " pipeline datasets:", length(new), "\n")
print(table(sbc_draws$cell))
print(table(avg$scenario[avg$rule == "none" & avg$route == "primary"]))
