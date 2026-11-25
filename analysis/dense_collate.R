# Collate the dense design into the tables of Parts 2 to 5.
#
#   Rscript analysis/dense_collate.R [<fetched directory> [<output file>]]
#
# Reads the files fetched by `PART_DIR=dense hpc/part3-hpc.sh fetch` (by default
# into ignore/dense/): out/<scenario>/rep_NNN.rds (model-average and
# single-equation scenarios), sbc/priors/<cell>.rds and
# sbc/out/<cell>/draw_NNN.rds. Writes (by default) data/dense/dense_tables.rds,
# a list of
# - `derivation` and `fine_derivation`: how the ratios of the dense and fine
#   series were chosen (`dense_derivation()`, `fine_derivation()`);
# - `scenarios` (with truths), `avg`, `eq` and `fits`: the model-average arm of
#   both designs, as in Parts 3 and 4;
# - `a_scenarios` (with truths), `a_eq`, `a_necbeta` and `a_timing`: the
#   single-equation arm, one row per dataset and stage, with each stage's
#   verdict under every rule;
# - `sbc_cells`, `sbc_draws`, `sbc_diag`, `sbc_ranks` and `sbc_nsec`: the SBC
#   cells, as in Part 5;
# - `meta`.
# Estimates, truths and the `nec` and `ec50` ranks are on the concentration
# scale. The thinned SBC draws go to the git-ignored
# <fetched directory>/dense_thin.rds.
args <- commandArgs(trailingOnly = TRUE)
src <- if (length(args) >= 1) args[1] else "ignore/dense"
dest <- if (length(args) >= 2) args[2] else "data/dense/dense_tables.rds"
for (f in c("R/simulate.R", "R/rules.R", "R/part2_average.R", "R/part3_sim.R",
            "R/part4_sim.R", "R/part4_sbc.R", "R/part4_score.R", "R/part5_sbc.R",
            "R/logaxis.R", "R/dense.R")) {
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

out <- read_all(file.path(src, "out"), "^rep_[0-9]+\\.rds$")
is_a <- vapply(out, function(o) identical(o$arm, "A"), logical(1))

# Model-average arm
pipe <- out[!is_a]
scenarios <- with_truths(rbind(dense_scenarios(design), fine_scenarios(design)),
                         dense_scenario)
avg <- dplyr::bind_rows(lapply(pipe, function(o) tag2(o, o$avg)))
eq <- dplyr::bind_rows(lapply(pipe, function(o) tag2(o, o$eq)))
decline <- c("nec3param", "nec4param", "neclin", "ecxlin", "ecxexp", "ecxsigm",
             "ecx4param", "ecxwb1", "ecxwb2", "ecxwb1p3", "ecxwb2p3", "ecxll5",
             "ecxll4", "ecxll3", "ecxflat")
fits <- dplyr::bind_rows(lapply(pipe, function(o) {
  data.frame(scenario = o$scenario, rep = o$rep, seed = o$seed,
             n_fitted = nrow(o$diag_primary),
             not_fitted = paste(setdiff(decline, o$diag_primary$model), collapse = ","),
             n_refitted = length(o$refitted), n_refit_errors = length(o$refit_errors),
             fit_s = o$timing$fit_s, refit_s = o$timing$refit_s,
             average_s = o$timing$average_s, new_programs = o$timing$new_programs,
             stringsAsFactors = FALSE)
}))

# Single-equation arm
single <- out[is_a]
a_scenarios <- with_truths(dense_a_scenarios(design), dense_a_scenario)

# Stop on an output fitted under another definition of its scenario, such as
# the fine design's pilot at ratio 1.164.
keys <- c("index", "offset", "beta", "nec", "ec50")
all_sc <- rbind(scenarios[, c("scenario", keys)], a_scenarios[, c("scenario", keys)])
stale <- vapply(out, function(o) {
  row <- all_sc[all_sc$scenario == o$scenario, keys, drop = FALSE]
  nrow(row) != 1L || !isTRUE(all.equal(unlist(o$spec[keys]), unlist(row[1, ]),
                                       check.attributes = FALSE))
}, logical(1))
if (any(stale)) {
  stop("outputs not fitted under the current scenarios: ",
       paste(unique(vapply(out[stale], `[[`, "", "scenario")), collapse = ", "),
       call. = FALSE)
}

a_eq <- dplyr::bind_rows(lapply(single, function(o) {
  tag2(o, cbind(seed = o$seed, o$eq))
}))
a_necbeta <- dplyr::bind_rows(lapply(single, function(o) tag2(o, o$necbeta)))
a_timing <- dplyr::bind_rows(lapply(single, function(o) tag2(o, o$timing)))

# SBC
cells <- dense_sbc_cells()
dds <- lapply(stats::setNames(seq_len(nrow(cells)), cells$cell),
              function(k) dense_sbc_design(design, cells[k, ]))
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
    sbc_cells, cells[, c("cell", "family", "scale", "trials", "cell_index")], by = "cell"
  )
  sbc_cells$offset <- vapply(sbc_cells$cell, function(cl) dds[[cl]]$offset, numeric(1))
}
draws <- read_all(file.path(src, "sbc", "out"), "^draw_[0-9]+\\.rds$")
sbc_draws <- dplyr::bind_rows(lapply(draws, function(o) {
  th <- as.list(o$theta)
  names(th) <- sub("^b_(.*)_Intercept$", "\\1", names(th))
  cbind(data.frame(cell = o$cell, equation = o$equation, design = o$design,
                   family = o$family, scale = o$scale, trials = o$trials, i = o$i,
                   seed_data = part4_sbc_seeds(cells$cell_index[cells$cell == o$cell],
                                               o$i)[["data"]],
                   flat = o$flags[["flat"]], rising = o$flags[["rising"]],
                   fit_error = !is.null(o$error), refit_error = !is.null(o$refit_error),
                   seconds = o$seconds,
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
saveRDS(list(derivation = dense_derivation(design),
             fine_derivation = fine_derivation(design), scenarios = scenarios, avg = avg,
             eq = eq, fits = fits, a_scenarios = a_scenarios, a_eq = a_eq,
             a_necbeta = a_necbeta, a_timing = a_timing, sbc_cells = sbc_cells,
             sbc_draws = sbc_draws, sbc_diag = sbc_diag, sbc_ranks = sbc_ranks,
             sbc_nsec = sbc_nsec, meta = meta),
        dest)
saveRDS(thin, file.path(src, "dense_thin.rds"))
cat("model-average datasets:", length(pipe), " single-equation datasets:", length(single),
    " SBC draws:", nrow(sbc_draws), " SBC fit errors:", sum(sbc_draws$fit_error), "\n")
print(table(avg$scenario[avg$rule == "none" & avg$route == "primary"]))
print(table(a_eq$scenario[a_eq$stage == "primary"]))
print(table(sbc_draws$cell))
if (nrow(sbc_nsec)) {
  cat("NSEC check: fits", nrow(sbc_nsec), " with any mismatch",
      sum(sbc_nsec$mismatch > 0), " largest difference",
      signif(max(sbc_nsec$max_diff), 3), "\n")
}
