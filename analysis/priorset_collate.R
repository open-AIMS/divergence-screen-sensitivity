# Collate the prior-set variants.
#
#   Rscript analysis/priorset_collate.R [<fetched directory> [<output file>]] [--partial]
#
# Reads the files fetched by `PART_DIR=priorset hpc/part3-hpc.sh fetch` (by
# default into ignore/priorset/): out/<scenario>/rep_NNN.rds (model-average and
# single-equation variants), priors/<scenario>.rds, sbc/priors/<cell>.rds and
# sbc/out/<cell>/draw_NNN.rds. The stored cells' outputs, fetched under
# ignore/<part>/, are read to confirm that each variant fitted the same data.
# Writes (by default) data/priorset/priorset_tables.rds, a list of
# - `scenarios` (with truths) and `a_scenarios`: the variants, each with its
#   stored scenario, the stored and variant prior sets, `index` (fit seeds)
#   and `data_index` (datasets);
# - `avg`, `eq` and `fits`: the model-average variants, as in Parts 3 and 4;
# - `a_eq`, `a_necbeta` and `a_timing`: the single-equation variants, as in
#   the dense tables;
# - `datasets`: one row per dataset, with its fit and data seeds and
#   `data_match`, which must be TRUE for every dataset;
# - `priors`: the fixed priors of every variant, one row per equation and
#   parameter;
# - `sbc_cells`, `sbc_draws`, `sbc_diag`, `sbc_ranks` and `sbc_nsec`: the SBC
#   variants, as in Part 5;
# - `meta`.
# Every table of fits has a `prior_type` column. Estimates, truths and the
# `nec` and `ec50` ranks are on the concentration scale. The thinned SBC draws
# go to the git-ignored <fetched directory>/priorset_thin.rds. Stops if an
# output differs from the current definitions or was not fitted at the
# production bayesnec commit, if a cell lacks datasets or draws, or if a
# dataset cannot be shown identical to its stored cell's because that output
# was not fetched (R/guard.R); rebuilding the SBC priors needs bayesnec.
# `--partial` (pilots only) reports incomplete cells instead of stopping.
args <- commandArgs(trailingOnly = TRUE)
partial <- "--partial" %in% args
args <- args[args != "--partial"]
src <- if (length(args) >= 1) args[1] else "ignore/priorset"
dest <- if (length(args) >= 2) args[2] else "data/priorset/priorset_tables.rds"
for (f in c("R/simulate.R", "R/rules.R", "R/part2_average.R", "R/part3_sim.R",
            "R/part3_run.R", "R/part2_run.R", "R/part4_sim.R", "R/part4_sbc.R",
            "R/part4_score.R", "R/part5_sbc.R", "R/logaxis.R", "R/dense.R",
            "R/priorset.R", "R/guard.R")) {
  source(f)
}
design <- part2_read_design("data/part2/design.rds")
read_all <- function(dir, pattern) {
  files <- list.files(dir, pattern = pattern, recursive = TRUE, full.names = TRUE)
  lapply(files, readRDS)
}
with_truths <- function(sc, get) {
  tr <- t(vapply(sc$scenario, function(s) part2_truth_all(get(design, s)), numeric(4)))
  colnames(tr) <- paste0("truth_", colnames(tr))
  cbind(sc, as.data.frame(tr), row.names = NULL)
}
tag2 <- function(x, d) {
  if (is.null(d) || !NROW(d)) return(NULL)
  cbind(scenario = x$scenario, rep = x$rep, d, stringsAsFactors = FALSE)
}

scenarios <- with_truths(priorset_scenarios(design), priorset_scenario)
a_scenarios <- with_truths(priorset_a_scenarios(design), priorset_a_scenario)
out <- read_all(file.path(src, "out"), "^rep_[0-9]+\\.rds$")
guard_outputs(out, dplyr::bind_rows(scenarios, a_scenarios),
              function(s, rep) part3_simulate(s, design, rep), label = "variant outputs")
is_a <- vapply(out, function(o) identical(o$arm, "A"), logical(1))

# Model-average variants
pipe <- out[!is_a]
avg <- dplyr::bind_rows(lapply(pipe, function(o) tag2(o, o$avg)))
eq <- dplyr::bind_rows(lapply(pipe, function(o) tag2(o, o$eq)))
guard_avg_seeds(avg, scenarios, "variant averages")
guard_commit(out, guard_allowed_commits(), "variant outputs")
guard_complete(vapply(out, `[[`, "", "scenario"), vapply(out, `[[`, 1, "rep"),
               c(stats::setNames(scenarios$n_datasets, scenarios$scenario),
                 stats::setNames(a_scenarios$n_datasets, a_scenarios$scenario)),
               partial, "variant datasets")
guard_rules(eq, label = "variant verdicts")
guard_rules(dplyr::bind_rows(lapply(out[vapply(out, function(o) identical(o$arm, "A"),
                                               logical(1))], `[[`, "eq")),
            label = "single-equation variant verdicts")
decline <- c("nec3param", "nec4param", "neclin", "ecxlin", "ecxexp", "ecxsigm",
             "ecx4param", "ecxwb1", "ecxwb2", "ecxwb1p3", "ecxwb2p3", "ecxll5",
             "ecxll4", "ecxll3", "ecxflat")
fits <- dplyr::bind_rows(lapply(pipe, function(o) {
  data.frame(scenario = o$scenario, rep = o$rep, seed = o$seed, data_seed = o$data_seed,
             n_fitted = nrow(o$diag_primary),
             not_fitted = paste(setdiff(decline, o$diag_primary$model), collapse = ","),
             n_refitted = length(o$refitted), n_refit_errors = length(o$refit_errors),
             fit_s = o$timing$fit_s, refit_s = o$timing$refit_s,
             average_s = o$timing$average_s, new_programs = o$timing$new_programs,
             stringsAsFactors = FALSE)
}))

# Single-equation variants
single <- out[is_a]
a_eq <- dplyr::bind_rows(lapply(single, function(o) {
  tag2(o, cbind(seed = o$seed, data_seed = o$data_seed, o$eq))
}))
a_necbeta <- dplyr::bind_rows(lapply(single, function(o) tag2(o, o$necbeta)))
a_timing <- dplyr::bind_rows(lapply(single, function(o) tag2(o, o$timing)))

# Each variant dataset against its stored cell's, where that was fetched.
defs <- dplyr::bind_rows(scenarios, a_scenarios)
datasets <- dplyr::bind_rows(lapply(out, function(o) {
  row <- as.list(defs[defs$scenario == o$scenario, ])
  data.frame(scenario = o$scenario, rep = o$rep, stored_scenario = row$stored_scenario,
             seed = o$seed, data_seed = o$data_seed,
             data_match = priorset_data_match(o$data, priorset_stored_path("ignore", row,
                                                                           o$rep)))
}))
if (!all(datasets$data_match %in% TRUE)) {
  off <- !datasets$data_match %in% TRUE
  stop("variant datasets not shown identical to their stored cell's (differ, or the ",
       "stored output was not fetched into ignore/): ",
       paste(unique(datasets$scenario[off]), collapse = ", "), call. = FALSE)
}

# Fixed priors of every variant
prior_files <- list.files(file.path(src, "priors"), "\\.rds$", full.names = TRUE)
priors <- dplyr::bind_rows(lapply(prior_files, function(f) {
  p <- readRDS(f)
  if (inherits(p, "brmsprior")) p <- list(nec4param = p)
  dplyr::bind_rows(lapply(names(p), function(m) {
    d <- as.data.frame(p[[m]])
    d <- d[nzchar(d$prior), ]
    data.frame(scenario = sub("\\.rds$", "", basename(f)), model = m,
               parameter = ifelse(nzchar(d$nlpar), d$nlpar, d$class), prior = d$prior,
               lb = d$lb, ub = d$ub, stringsAsFactors = FALSE)
  }))
}))

# SBC variants
cells <- priorset_sbc_cells(design)
dds <- lapply(stats::setNames(seq_len(nrow(cells)), cells$cell),
              function(k) priorset_sbc_design(design, cells[k, ]))
pri <- read_all(file.path(src, "sbc", "priors"), "\\.rds$")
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
    sbc_cells, cells[, c("cell", "base_cell", "prior_type", "family", "scale", "trials",
                         "cell_index")], by = "cell"
  )
}
draws <- read_all(file.path(src, "sbc", "out"), "^draw_[0-9]+\\.rds$")
guard_sbc(draws, cells, pri, function(row) priorset_sbc_design(design, row),
          label = "variant SBC outputs")
guard_commit(draws, guard_allowed_commits(), "variant SBC outputs")
guard_commit(pri, guard_allowed_commits(), "variant SBC prior files")
guard_complete(vapply(draws, `[[`, "", "cell"), vapply(draws, `[[`, 1, "i"),
               stats::setNames(rep(500L, nrow(cells)), cells$cell), partial,
               "variant SBC draws")
tag <- function(o, d) {
  if (is.null(d) || !NROW(d)) return(NULL)
  cbind(cell = o$cell, equation = o$equation, design = o$design, i = o$i,
        as.data.frame(d), stringsAsFactors = FALSE)
}
sbc_draws <- dplyr::bind_rows(lapply(draws, function(o) {
  th <- as.list(o$theta)
  names(th) <- sub("^b_(.*)_Intercept$", "\\1", names(th))
  ci <- cells$cell_index[cells$cell == o$cell]
  cbind(data.frame(cell = o$cell, equation = o$equation, design = o$design,
                   family = o$family, scale = o$scale, trials = o$trials, i = o$i,
                   seed_data = part4_sbc_seeds(ci, o$i)[["data"]],
                   seed_fit = part4_sbc_seeds(ci, o$i)[["fit"]], seed_prior = 9e8 + ci,
                   flat = o$flags[["flat"]], rising = o$flags[["rising"]],
                   fit_error = !is.null(o$error), refit_error = !is.null(o$refit_error),
                   seconds = o$seconds,
                   step_share = part4_step_share(o$data, dds[[o$cell]]$conc),
                   stringsAsFactors = FALSE),
        as.data.frame(th))
}))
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

sessions <- c(lapply(draws, `[[`, "session"), lapply(out, `[[`, "session"))
meta <- list(
  n_sbc = length(draws), n_pipe = length(pipe), n_single = length(single),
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
saveRDS(add_prior_type(list(scenarios = scenarios, a_scenarios = a_scenarios, avg = avg,
                            eq = eq, fits = fits, a_eq = a_eq, a_necbeta = a_necbeta,
                            a_timing = a_timing, datasets = datasets, priors = priors,
                            sbc_cells = sbc_cells, sbc_draws = sbc_draws,
                            sbc_diag = sbc_diag, sbc_ranks = sbc_ranks,
                            sbc_nsec = sbc_nsec, meta = meta), design),
        dest)
saveRDS(thin, file.path(src, "priorset_thin.rds"))
cat("model-average datasets:", length(pipe), " single-equation datasets:", length(single),
    " SBC draws:", nrow(sbc_draws), " SBC fit errors:", sum(sbc_draws$fit_error), "\n")
cat("datasets identical to the stored cell's:", sum(datasets$data_match, na.rm = TRUE),
    "of", sum(!is.na(datasets$data_match)), "compared\n")
if (nrow(sbc_nsec)) {
  cat("NSEC check: fits", nrow(sbc_nsec), " with any mismatch",
      sum(sbc_nsec$mismatch > 0), " largest difference",
      signif(max(sbc_nsec$max_diff), 3), "\n")
}
