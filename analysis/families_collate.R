# Collate the families analysis (plan section 6).
#
#   Rscript analysis/families_collate.R [<fetched directory> [<output file>]] [--partial]
#
# Reads the files fetched by `PART_DIR=families hpc/part3-hpc.sh fetch` (by
# default into ignore/families/): out/<scenario>/rep_NNN.rds,
# priors/<scenario>.rds, sbc/priors/<cell>.rds, sbc/out/<cell>/draw_NNN.rds
# (first runs) and sbc/second/<cell>/draw_NNN.rds (second runs). The outputs
# of the comparators of the `all` set are read from ignore/recfit/out/ and
# ignore/priorset/out/, and those of the stored decline cells whose datasets
# it fits from ignore/part2/armB/ and ignore/logaxis/. Writes (by default)
# data/families/families_tables.rds, a list of
# - `dispersion`: data/families/dispersion.csv, and `dispersion_used`, the
#   values of R/families.R with the records they come from;
# - `scenarios` (with truths), `avg`, `eq` and `fits`: the pipeline, as in
#   Parts 3 and 4; `fits` names the equations of the set that bnec() did not
#   fit;
# - `weights`: the weight each rule's average gave each equation, by dataset
#   and route, with `hormesis` marking the hormesis equations;
# - `datasets`: the seeds of every dataset, and for the `all` set whether it
#   is identical to the stored decline cell's (`stored_match`, NA where that
#   output was not fetched);
# - `priors`: the fixed priors of every scenario, one row per equation and
#   parameter;
# - `sbc_cells`, `sbc_draws`, `sbc_diag`, `sbc_ranks` and `sbc_nsec`: the
#   first SBC runs, as in Part 5;
# - `sbc2_draws`, `sbc2_diag`, `sbc2_ranks`, `sbc2_nsec` and `paired`: the
#   second runs, as in data/sbc2;
# - `meta`.
# Every table of fits has a `prior_type` column. Estimates, truths and the
# `nec` and `ec50` ranks are on the concentration scale. The thinned SBC draws
# go to the git-ignored <fetched directory>/families_thin.rds. Stops if an
# output's truth, prior set, index, offset, dispersion, equation set, seeds,
# data or fixed prior differs from the current definitions; if it was not
# fitted at the production bayesnec commit; if its averages, the equations
# they drop or their weights are not consistent with its equations
# (`families_output_problems()`, which rebuilds the weights); if an SBC rank
# or divergent share is not consistent with its run; if an `all` dataset's
# decline equations are not its comparator's fits or its data are not the
# stored decline cell's; or if a scenario or cell lacks datasets or draws
# (R/guard.R). Rebuilding priors and weights needs bayesnec. `--partial`
# (pilots only) reports incomplete cells, comparators not fetched and second
# runs made before their first, instead of stopping, records `partial` in
# `meta`, and without an output file writes to
# <fetched directory>/families_tables_partial.rds rather than data/.
args <- commandArgs(trailingOnly = TRUE)
partial <- "--partial" %in% args
args <- args[args != "--partial"]
src <- if (length(args) >= 1) args[1] else "ignore/families"
dest <- if (length(args) >= 2) {
  args[2]
} else if (partial) {
  file.path(src, "families_tables_partial.rds")
} else {
  "data/families/families_tables.rds"
}
for (f in c("R/simulate.R", "R/rules.R", "R/average.R", "R/part2_average.R", "R/part3_sim.R",
            "R/part3_run.R", "R/part2_run.R", "R/part4_sim.R", "R/part4_sbc.R",
            "R/part4_score.R", "R/part5_sbc.R", "R/logaxis.R", "R/dense.R",
            "R/priorset.R", "R/sbc2.R", "R/guard.R", "R/families.R")) {
  source(f)
}
suppressPackageStartupMessages(library(bayesnec))
design <- part2_read_design("data/part2/design.rds")
if (!identical(sort(bayesnec::models()$hormesis), sort(families_hormesis))) {
  stop("families_hormesis is not bayesnec::models()$hormesis", call. = FALSE)
}
read_all <- function(dir, pattern) {
  files <- list.files(dir, pattern = pattern, recursive = TRUE, full.names = TRUE)
  lapply(files, readRDS)
}
tag2 <- function(x, d) {
  if (is.null(d) || !NROW(d)) return(NULL)
  cbind(scenario = x$scenario, rep = x$rep, d, stringsAsFactors = FALSE)
}
# Entries compared as text, so that the order of rows does not matter.
prior_key <- function(x) {
  x <- as.data.frame(x)[, c("prior", "class", "nlpar", "lb", "ub")]
  x[is.na(x)] <- ""
  sort(do.call(paste, c(x, sep = "|")))
}
same_prior <- function(a, b) {
  if (inherits(a, "brmsprior")) return(identical(prior_key(a), prior_key(b)))
  identical(sort(names(a)), sort(names(b))) &&
    all(vapply(names(a), function(m) identical(prior_key(a[[m]]), prior_key(b[[m]])),
               logical(1)))
}
with_prior <- function(t, key, lookup) {
  if (!NROW(t)) return(t)
  t$prior_type <- lookup$prior_type[match(t[[key]], lookup[[key]])]
  t
}
fields <- c(guard_fields, "phi", "model_set", "fit_index")

# Pipeline
sc <- families_scenarios(design)
tr <- t(vapply(sc$scenario, function(s) part2_truth_all(families_scenario(design, s)),
               numeric(4)))
colnames(tr) <- paste0("truth_", colnames(tr))
scenarios <- cbind(sc, as.data.frame(tr), row.names = NULL)
out <- read_all(file.path(src, "out"), "^rep_[0-9]+\\.rds$")
# Fields first, so that an output lacking one is named rather than failing below.
bad <- unlist(lapply(out, function(o) {
  need <- c("spec", "truth", "seed", "data_seed", "data")
  lack <- need[vapply(need, function(k) is.null(o[[k]]), logical(1))]
  if (length(lack)) sprintf("%s dataset %s: lacks %s", o$scenario, o$rep,
                            paste(lack, collapse = ", "))
}))
guard_stop(bad, "families outputs")
guard_outputs(out, scenarios, function(s, rep) part3_simulate(s, design, rep),
              label = "families outputs", fields = fields)
avg <- dplyr::bind_rows(lapply(out, function(o) tag2(o, o$avg)))
eq <- dplyr::bind_rows(lapply(out, function(o) tag2(o, o$eq)))
guard_avg_seeds(avg, scenarios, "families averages")
guard_commit(out, guard_allowed_commits(), "families outputs")
guard_complete(vapply(out, `[[`, "", "scenario"), vapply(out, `[[`, 1, "rep"),
               stats::setNames(scenarios$n_datasets, scenarios$scenario), partial,
               "families datasets")
guard_rules(eq, label = "families verdicts")
bad <- unlist(lapply(out, function(o) {
  why <- families_output_problems(o)
  if (length(why)) sprintf("%s dataset %d: %s", o$scenario, o$rep, why)
}))
guard_stop(bad, "families averages and weights")
weights <- dplyr::bind_rows(lapply(out, function(o) tag2(o, o$weights)))
if (NROW(weights)) weights$hormesis <- weights$model %in% families_hormesis

# The decline equations of an `all` dataset are its comparator's fits.
is_all <- vapply(out, function(o) identical(part3_model_set(o$spec), "all"), logical(1))
cmp <- lapply(out[is_all], function(o) {
  families_comparator_match(o, as.list(scenarios[scenarios$scenario == o$scenario, ]),
                            "ignore")
})
cmp_status <- vapply(cmp, `[[`, "", "status")
guard_stop(unlist(lapply(which(cmp_status == "differ"), function(k) {
  sprintf("%s dataset %d: %s", out[is_all][[k]]$scenario, out[is_all][[k]]$rep, cmp[[k]]$why)
})), "families all set against its comparators")
if (any(cmp_status == "missing")) {
  msg <- paste(sum(cmp_status == "missing"), "all-set datasets have no comparator output",
               "fetched, so their shared fits are not compared")
  if (!partial) stop(msg, call. = FALSE)
  message(msg)
}

sets <- bayesnec::models()
fits <- dplyr::bind_rows(lapply(out, function(o) {
  ms <- part3_model_set(o$spec)
  data.frame(scenario = o$scenario, rep = o$rep, seed = o$seed, data_seed = o$data_seed,
             model_set = ms, n_set = length(sets[[ms]]), n_fitted = nrow(o$diag_primary),
             not_fitted = paste(setdiff(sets[[ms]], o$diag_primary$model), collapse = ","),
             n_refitted = length(o$refitted), n_refit_errors = length(o$refit_errors),
             fit_s = o$timing$fit_s, refit_s = o$timing$refit_s,
             average_s = o$timing$average_s, new_programs = o$timing$new_programs,
             stringsAsFactors = FALSE)
}))
datasets <- dplyr::bind_rows(lapply(out, function(o) {
  row <- as.list(scenarios[scenarios$scenario == o$scenario, ])
  data.frame(scenario = o$scenario, rep = o$rep, data_index = row$data_index,
             seed = o$seed, data_seed = o$data_seed,
             stored_scenario = row$stored_scenario,
             stored_match = if (is.na(row$source)) NA else
               priorset_data_match(o$data, families_stored_path("ignore", row, o$rep)),
             stringsAsFactors = FALSE)
}))
if (any(datasets$stored_match %in% FALSE)) {
  stop("datasets of the all set differ from their stored decline cell's: ",
       paste(unique(datasets$scenario[datasets$stored_match %in% FALSE]), collapse = ", "),
       call. = FALSE)
}
unmatched <- !is.na(datasets$stored_scenario) & is.na(datasets$stored_match)
if (any(unmatched)) {
  msg <- paste(sum(unmatched), "all-set datasets not compared with the stored decline",
               "cell's, whose outputs were not fetched into ignore/")
  if (!partial) stop(msg, call. = FALSE)
  message(msg)
}

# Fixed priors of every scenario, which must be the current definition's
prior_files <- list.files(file.path(src, "priors"), "\\.rds$", full.names = TRUE)
names(prior_files) <- sub("\\.rds$", "", basename(prior_files))
missing <- setdiff(unique(vapply(out, `[[`, "", "scenario")), names(prior_files))
guard_stop(sprintf("%s has outputs but no prior file", missing), "families priors")
bad <- character()
for (s in names(prior_files)) {
  if (!s %in% scenarios$scenario) {
    bad <- c(bad, paste(s, "has no current definition"))
    next
  }
  rebuilt <- suppressMessages(part3_priors(families_scenario(design, s), design))
  if (!same_prior(readRDS(prior_files[[s]]), rebuilt)) bad <- c(bad, paste(s, "prior"))
}
guard_stop(bad, "families priors")
priors <- dplyr::bind_rows(lapply(names(prior_files), function(s) {
  p <- readRDS(prior_files[[s]])
  dplyr::bind_rows(lapply(names(p), function(m) {
    d <- as.data.frame(p[[m]])
    d <- d[nzchar(d$prior), ]
    data.frame(scenario = s, model = m,
               parameter = ifelse(nzchar(d$nlpar), d$nlpar, d$class), prior = d$prior,
               lb = d$lb, ub = d$ub, stringsAsFactors = FALSE)
  }))
}))

# SBC first runs
cells <- families_sbc_cells()
dds <- lapply(stats::setNames(seq_len(nrow(cells)), cells$cell),
              function(k) families_sbc_design(design, cells[k, ]))
pri <- read_all(file.path(src, "sbc", "priors"), "\\.rds$")
draws <- read_all(file.path(src, "sbc", "out"), "^draw_[0-9]+\\.rds$")
guard_sbc(draws, cells, pri, function(row) dds[[row$cell]], label = "families SBC outputs")
bad <- character()
for (p in pri) {
  row <- cells[cells$cell == p$cell$cell, ]
  if (nrow(row) != 1L) {
    bad <- c(bad, paste(p$cell$cell, "has no current definition"))
    next
  }
  if (!same_prior(p$prior, part5_sbc_prior(row$equation, dds[[row$cell]]))) {
    bad <- c(bad, paste(row$cell, "prior"))
  }
}
# The fields a run stores of its cell, and its ranks and divergent shares.
sbc_run_problems <- function(o) {
  row <- cells[cells$cell == o$cell, ]
  if (nrow(row) != 1L) return(paste(o$cell, "has no current definition"))
  why <- families_sbc_problems(o)
  for (k in c("equation", "design", "family")) {
    if (!guard_same(o[[k]], row[[k]])) why <- c(why, k)
  }
  if (length(why)) sprintf("%s draw %d: %s", o$cell, o$i, why)
}
for (o in draws) {
  ci <- cells$cell_index[cells$cell == o$cell]
  if (!guard_same_seed(o$seeds[c("data", "fit")], part4_sbc_seeds(ci, o$i))) {
    bad <- c(bad, sprintf("%s draw %d: seeds", o$cell, o$i))
  }
  bad <- c(bad, sbc_run_problems(o))
}
guard_stop(bad, "families SBC priors, seeds and ranks")
guard_commit(draws, guard_allowed_commits(), "families SBC outputs")
guard_commit(pri, guard_allowed_commits(), "families SBC prior files")
guard_complete(vapply(draws, `[[`, "", "cell"), vapply(draws, `[[`, 1, "i"),
               stats::setNames(cells$n_draws, cells$cell), partial, "families SBC draws")
tag <- function(o, d) {
  if (is.null(d) || !NROW(d)) return(NULL)
  cbind(cell = o$cell, equation = o$equation, design = o$design, i = o$i,
        as.data.frame(d), stringsAsFactors = FALSE)
}
sbc_cells <- dplyr::bind_rows(lapply(pri, function(p) {
  ps <- p$prior_summary[p$prior_summary$source == "user", ]
  data.frame(cell = p$cell$cell,
             priors = paste0(ifelse(nzchar(ps$nlpar), ps$nlpar, ps$class), " ~ ",
                             ps$prior, ifelse(nzchar(ps$ub), paste0(" [", ps$lb, ", ",
                                                                   ps$ub, "]"), ""),
                             collapse = "; "),
             n_params = nrow(ps), n_user = sum(p$prior_summary$source == "user"),
             min_prior_ess = min(p$ess), stringsAsFactors = FALSE)
}))
if (nrow(sbc_cells)) {
  sbc_cells <- dplyr::left_join(cells, sbc_cells, by = "cell")
  sbc_cells$offset <- vapply(sbc_cells$cell, function(cl) dds[[cl]]$offset, numeric(1))
  sbc_cells$dispersion_prior <- vapply(sbc_cells$cell, function(cl) {
    dds[[cl]]$dispersion_prior
  }, "")
  sbc_cells <- sbc_cells[sbc_cells$cell %in% vapply(pri, function(p) p$cell$cell, ""), ]
}
sbc_draws <- dplyr::bind_rows(lapply(draws, function(o) {
  th <- as.list(o$theta)
  names(th) <- sub("^b_(.*)_Intercept$", "\\1", names(th))
  row <- cells[cells$cell == o$cell, ]
  ci <- row$cell_index
  cbind(data.frame(cell = o$cell, equation = row$equation, design = row$design,
                   family = row$family, scale = row$scale, trials = row$trials, i = o$i,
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

# Second runs
runs <- read_all(file.path(src, "sbc", "second"), "^draw_[0-9]+\\.rds$")
guard_sbc2(runs, cells,
           prior_file = function(row) file.path(src, "sbc", "priors", paste0(row$cell, ".rds")),
           design_of = function(row) dds[[row$cell]], label = "families second runs")
first_data <- stats::setNames(lapply(draws, `[[`, "data"),
                              vapply(draws, function(o) paste(o$cell, o$i), ""))
bad <- unlist(lapply(runs, function(o) {
  why <- character()
  if (!guard_same(o$prior_type, cells$prior_type[cells$cell == o$cell])) why <- "prior set"
  f <- first_data[[paste(o$cell, o$i)]]
  if (!is.null(f) && !identical(as.numeric(f), as.numeric(o$data))) {
    why <- c(why, "data differ from the first run's")
  }
  c(if (length(why)) sprintf("%s draw %d: %s", o$cell, o$i, why), sbc_run_problems(o))
}))
guard_stop(bad, "families second runs")
guard_commit(runs, guard_allowed_commits(), "families second runs")
guard_complete(vapply(runs, `[[`, "", "cell"), vapply(runs, `[[`, 1, "i"),
               stats::setNames(cells$n_draws, cells$cell), partial, "families second runs")
sbc2_draws <- dplyr::bind_rows(lapply(runs, function(o) {
  data.frame(cell = o$cell, equation = o$equation, design = o$design, source = o$source,
             i = o$i, seed_data = o$seeds[["data"]], seed_first = o$seeds[["fit"]],
             seed_second = o$seeds[["second"]], data_match = o$data_match,
             theta_match = o$theta_match, fit_error = !is.null(o$error),
             seconds = o$seconds, stringsAsFactors = FALSE)
}))
sbc2_diag <- dplyr::bind_rows(lapply(runs, function(o) tag(o, o$diag)))
sbc2_ranks <- dplyr::bind_rows(lapply(runs, function(o) tag(o, o$ranks)))
sbc2_nsec <- dplyr::bind_rows(lapply(runs, function(o) {
  if (is.null(o$nsec_ref)) return(NULL)
  tag(o, data.frame(route = names(o$nsec_ref), nsec_ref = unname(o$nsec_ref),
                    o$nsec_check, row.names = NULL))
}))
if (any(sbc2_draws$data_match %in% FALSE | sbc2_draws$theta_match %in% FALSE)) {
  stop("second runs whose data or truths differ from their first run's", call. = FALSE)
}
# sbc2.txt runs after sbc.txt, so each second run compared itself with its first.
unpaired <- is.na(sbc2_draws$data_match) | is.na(sbc2_draws$theta_match)
if (any(unpaired)) {
  msg <- paste(sum(unpaired), "second runs were made before their first run's output existed")
  if (!partial) stop(msg, call. = FALSE)
  message(msg)
}
# One row per draw, quantity and route (primary, refit, second), with the
# run's own divergent share and those of the first run's default route and of
# the second run, as data/sbc2's `paired`.
paired <- NULL
if (NROW(sbc2_diag) && NROW(sbc_diag)) {
  second_div <- dplyr::select(sbc2_diag, cell, i, div_second = div_ratio)
  first_div <- sbc_diag |>
    dplyr::filter(route == "primary") |>
    dplyr::select(cell, i, div_first = div_ratio)
  paired <- dplyr::bind_rows(
    sbc_ranks |>
      dplyr::select(cell, i, route, quantity, rank, L) |>
      dplyr::inner_join(dplyr::select(sbc_diag, cell, i, route, div_own = div_ratio),
                        by = c("cell", "i", "route")),
    sbc2_ranks |>
      dplyr::select(cell, i, route, quantity, rank, L) |>
      dplyr::inner_join(dplyr::select(sbc2_diag, cell, i, route, div_own = div_ratio),
                        by = c("cell", "i", "route"))
  ) |>
    dplyr::inner_join(second_div, by = c("cell", "i")) |>
    dplyr::inner_join(first_div, by = c("cell", "i")) |>
    dplyr::left_join(dplyr::select(cells, cell, equation, design, family, source),
                     by = "cell") |>
    dplyr::relocate(cell, equation, design, source, family, i, route, quantity)
}
thin <- dplyr::bind_rows(lapply(c(draws, runs), function(o) {
  if (is.null(o$thin)) return(NULL)
  dplyr::bind_rows(lapply(names(o$thin), function(r) {
    tag(o, cbind(route = r, j = seq_len(nrow(o$thin[[r]])), o$thin[[r]]))
  }))
}))

disp <- utils::read.csv("data/families/dispersion.csv", stringsAsFactors = FALSE)
med <- c(shape = stats::median(disp$dispersion[disp$family == "negbinomial"]),
         phi = stats::median(disp$dispersion[disp$family == "beta_binomial"]),
         trials = stats::median(disp$trials_median[disp$family == "beta_binomial"]))
used <- c(shape = families_nb$shape, phi = families_bb$phi, trials = families_bb$trials)
if (!isTRUE(all.equal(signif(med, 2), used)) ||
      !identical(lapply(families_records, sort),
                 lapply(split(disp$anon_id, disp$family)[names(families_records)], sort))) {
  stop("data/families/dispersion.csv does not give families_nb, families_bb and ",
       "families_records in R/families.R", call. = FALSE)
}
dispersion_used <- data.frame(
  family = c("negbinomial", "negbinomial", "beta_binomial", "beta_binomial", "beta_binomial",
             "negbinomial"),
  quantity = c("shape", "top", "phi", "trials", "top",
               paste0("shape_", families_nb_low$tag)),
  value = c(families_nb$shape, families_nb$top, families_bb$phi, families_bb$trials,
            families_bb$top, families_nb_low$shape),
  records = c(rep(paste(families_records$negbinomial, collapse = ","), 2),
              rep(paste(families_records$beta_binomial, collapse = ","), 2),
              "part4_binomial_top", "set: control coefficient of variation 0.050"),
  stringsAsFactors = FALSE
)
sessions <- c(lapply(draws, `[[`, "session"), lapply(runs, `[[`, "session"),
              lapply(out, `[[`, "session"))
meta <- list(
  n_pipe = length(out), n_sbc = length(draws), n_sbc2 = length(runs),
  bayesnec_sha = unique(vapply(sessions, function(s) {
    if (is.null(s$bayesnec_sha)) NA_character_ else s$bayesnec_sha
  }, "")),
  provenance = unique(unlist(lapply(sessions, function(s) {
    grep("^compendium_commit", s$provenance, value = TRUE)
  }))),
  hosts = table(vapply(sessions, function(s) if (is.null(s$host)) NA_character_ else s$host,
                       "")),
  partial = partial, L = part4_sbc_L, rules = part3_rules(),
  dispersion_prior = vapply(c("negbinomial", "beta_binomial"), families_dispersion_prior, ""),
  seed_offset = sbc2_seed_offset, hormesis = families_hormesis
)
sp <- scenarios[, c("scenario", "prior_type")]
cp <- cells[, c("cell", "prior_type")]
tables <- list(
  dispersion = disp, dispersion_used = dispersion_used, scenarios = scenarios,
  avg = with_prior(avg, "scenario", sp), eq = with_prior(eq, "scenario", sp),
  fits = with_prior(fits, "scenario", sp), weights = with_prior(weights, "scenario", sp),
  datasets = with_prior(datasets, "scenario", sp), priors = with_prior(priors, "scenario", sp),
  sbc_cells = sbc_cells, sbc_draws = with_prior(sbc_draws, "cell", cp),
  sbc_diag = with_prior(sbc_diag, "cell", cp), sbc_ranks = with_prior(sbc_ranks, "cell", cp),
  sbc_nsec = with_prior(sbc_nsec, "cell", cp), sbc2_draws = with_prior(sbc2_draws, "cell", cp),
  sbc2_diag = with_prior(sbc2_diag, "cell", cp), sbc2_ranks = with_prior(sbc2_ranks, "cell", cp),
  sbc2_nsec = with_prior(sbc2_nsec, "cell", cp), paired = with_prior(paired, "cell", cp),
  meta = meta
)
dir.create(dirname(dest), recursive = TRUE, showWarnings = FALSE)
saveRDS(tables, dest)
saveRDS(thin, file.path(src, "families_thin.rds"))
cat("pipeline datasets:", length(out), " SBC draws:", length(draws), " second runs:",
    length(runs), " SBC fit errors:", sum(sbc_draws$fit_error),
    sum(sbc2_draws$fit_error), "\n")
if (nrow(datasets)) {
  cat("all-set datasets identical to the stored decline cell's:",
      sum(datasets$stored_match, na.rm = TRUE), "of",
      sum(!is.na(datasets$stored_match)), "compared\n")
}
print(table(avg$scenario[avg$rule == "none" & avg$route == "primary"]))
print(table(sbc_draws$cell))
print(table(sbc2_draws$cell))
