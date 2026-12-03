# Collate the betaprior analysis (plan section 5).
#
#   Rscript analysis/betaprior_collate.R [<fetched directory> [<output file>]] [--partial]
#
# Reads the files fetched by `PART_DIR=betaprior hpc/part3-hpc.sh fetch` (by
# default into ignore/betaprior/): out/<scenario>/rep_NNN.rds,
# priors/<scenario>.rds, sbc/priors/<cell>.rds, sbc/out/<cell>/draw_NNN.rds
# (first runs) and sbc/second/<cell>/draw_NNN.rds (second runs). The
# comparators' outputs are read from ignore/priorset/out/ and
# ignore/recfit/out/, and their stored datasets from ignore/part2/armB/ and
# ignore/logaxis/. Writes (by default) data/betaprior/betaprior_tables.rds, a
# list of
# - `beta_priors`: the derived prior on `beta` of each equation, design and
#   level, with the band of widths it allows; `unchanged`: the equations of the
#   decline set whose priors are the comparator's;
# - `scenarios` (with truths), `avg`, `eq`, `fits`, `weights`, `datasets` and
#   `priors`: the pipeline, as data/families; `datasets$stored_match` says
#   whether a dataset is the comparator's, and `comparator_match` whether its
#   unchanged equations were fitted as the comparator fitted them;
# - `sbc_cells`, `sbc_draws`, `sbc_diag`, `sbc_ranks` and `sbc_nsec`: the
#   first SBC runs, as in Part 5;
# - `sbc2_draws`, `sbc2_diag`, `sbc2_ranks`, `sbc2_nsec` and `paired`: the
#   second runs, as in data/sbc2;
# - `meta`.
# Estimates, truths and the `nec` and `ec50` ranks are on the concentration
# scale. The thinned SBC draws go to the git-ignored
# <fetched directory>/betaprior_thin.rds. Stops if a width constant differs
# from bayesnec's curve; if an output's truth, index, level, seeds, data or
# fixed prior differs from the current definitions; if it was not fitted at
# the production bayesnec commit; if its averages, the equations they drop or
# their weights are not consistent with its equations
# (`families_output_problems()`); if a dataset differs from the comparator's
# stored dataset, or an equation whose prior is unchanged was fitted
# otherwise than in the comparator; if an SBC rank or divergent share is not
# consistent with its run; or if a scenario or cell lacks datasets or draws.
# `--partial` (pilots only) reports incomplete cells, comparators not fetched
# and second runs made before their first, instead of stopping, records
# `partial` in `meta`, and without an output file writes to
# <fetched directory>/betaprior_tables_partial.rds rather than data/.
args <- commandArgs(trailingOnly = TRUE)
partial <- "--partial" %in% args
args <- args[args != "--partial"]
src <- if (length(args) >= 1) args[1] else "ignore/betaprior"
dest <- if (length(args) >= 2) {
  args[2]
} else if (partial) {
  file.path(src, "betaprior_tables_partial.rds")
} else {
  "data/betaprior/betaprior_tables.rds"
}
for (f in c("R/simulate.R", "R/rules.R", "R/average.R", "R/part2_fit.R", "R/part2_average.R",
            "R/part3_sim.R",
            "R/part3_run.R", "R/part2_run.R", "R/part4_sim.R", "R/part4_sbc.R",
            "R/part4_score.R", "R/part5_sbc.R", "R/logaxis.R", "R/dense.R",
            "R/priorset.R", "R/sbc2.R", "R/guard.R", "R/families.R", "R/betaprior.R")) {
  source(f)
}
suppressPackageStartupMessages(library(bayesnec))
design <- part2_read_design("data/part2/design.rds")
off <- abs(vapply(names(betaprior_width), betaprior_width_numeric, numeric(1)) -
             betaprior_width)
if (any(off > 1e-8)) {
  stop("betaprior_width differs from bayesnec's curves for ",
       paste(names(off)[off > 1e-8], collapse = ", "), call. = FALSE)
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
fields <- c(guard_fields, "fit_index", "c", "level", "comparator")

# Derived priors
sc <- betaprior_scenarios(design)
beta_priors <- dplyr::bind_rows(lapply(seq_len(nrow(sc)), function(k) {
  s <- as.list(sc[k, ])
  cbind(design = s$base_cell, level = s$level,
        betaprior_table(betaprior_axis(s, design), s$c), stringsAsFactors = FALSE)
})) |> dplyr::distinct()
cells <- betaprior_sbc_cells()
decline <- bayesnec::models()$decline
unchanged <- setdiff(decline, names(betaprior_width))

# Pipeline
tr <- t(vapply(sc$scenario, function(s) part2_truth_all(betaprior_scenario(design, s)),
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
guard_stop(bad, "betaprior outputs")
guard_outputs(out, scenarios, function(s, rep) part3_simulate(s, design, rep),
              label = "betaprior outputs", fields = fields)
avg <- dplyr::bind_rows(lapply(out, function(o) tag2(o, o$avg)))
eq <- dplyr::bind_rows(lapply(out, function(o) tag2(o, o$eq)))
guard_avg_seeds(avg, scenarios, "betaprior averages")
guard_commit(out, guard_allowed_commits(), "betaprior outputs")
guard_complete(vapply(out, `[[`, "", "scenario"), vapply(out, `[[`, 1, "rep"),
               stats::setNames(scenarios$n_datasets, scenarios$scenario), partial,
               "betaprior datasets")
guard_rules(eq, label = "betaprior verdicts")
bad <- unlist(lapply(out, function(o) {
  why <- families_output_problems(o)
  if (length(why)) sprintf("%s dataset %d: %s", o$scenario, o$rep, why)
}))
guard_stop(bad, "betaprior averages and weights")
weights <- dplyr::bind_rows(lapply(out, function(o) tag2(o, o$weights)))

# The equations whose prior is unchanged are the comparator's fits, and every
# dataset is the comparator's.
cmp <- lapply(out, function(o) {
  families_comparator_match(o, as.list(scenarios[scenarios$scenario == o$scenario, ]),
                            "ignore", models = unchanged)
})
cmp_status <- vapply(cmp, `[[`, "", "status")
guard_stop(unlist(lapply(which(cmp_status == "differ"), function(k) {
  sprintf("%s dataset %d: %s", out[[k]]$scenario, out[[k]]$rep, cmp[[k]]$why)
})), "betaprior unchanged equations against their comparators")
if (any(cmp_status == "missing")) {
  msg <- paste(sum(cmp_status == "missing"), "datasets have no comparator output fetched,",
               "so their unchanged equations are not compared")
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
datasets <- dplyr::bind_rows(lapply(seq_along(out), function(k) {
  o <- out[[k]]
  row <- as.list(scenarios[scenarios$scenario == o$scenario, ])
  data.frame(scenario = o$scenario, rep = o$rep, data_index = row$data_index,
             fit_index = row$fit_index, seed = o$seed, data_seed = o$data_seed,
             comparator = row$comparator, stored_scenario = row$stored_scenario,
             stored_match = priorset_data_match(o$data, priorset_stored_path("ignore", row,
                                                                             o$rep)),
             comparator_match = cmp_status[k], stringsAsFactors = FALSE)
}))
if (any(datasets$stored_match %in% FALSE)) {
  stop("datasets differ from their comparator's: ",
       paste(unique(datasets$scenario[datasets$stored_match %in% FALSE]), collapse = ", "),
       call. = FALSE)
}
if (any(is.na(datasets$stored_match))) {
  msg <- paste(sum(is.na(datasets$stored_match)), "datasets not compared with the",
               "comparator's stored dataset, whose outputs were not fetched into ignore/")
  if (!partial) stop(msg, call. = FALSE)
  message(msg)
}

# Fixed priors of every scenario, which must be the current definition's
prior_files <- list.files(file.path(src, "priors"), "\\.rds$", full.names = TRUE)
names(prior_files) <- sub("\\.rds$", "", basename(prior_files))
missing <- setdiff(unique(vapply(out, `[[`, "", "scenario")), names(prior_files))
guard_stop(sprintf("%s has outputs but no prior file", missing), "betaprior priors")
bad <- character()
for (s in names(prior_files)) {
  if (!s %in% scenarios$scenario) {
    bad <- c(bad, paste(s, "has no current definition"))
    next
  }
  rebuilt <- suppressMessages(betaprior_priors(betaprior_scenario(design, s), design))
  if (!same_prior(readRDS(prior_files[[s]]), rebuilt)) bad <- c(bad, paste(s, "prior"))
}
guard_stop(bad, "betaprior priors")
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
dds <- lapply(stats::setNames(seq_len(nrow(cells)), cells$cell),
              function(k) betaprior_sbc_design(design, cells[k, ]))
pri <- read_all(file.path(src, "sbc", "priors"), "\\.rds$")
draws <- read_all(file.path(src, "sbc", "out"), "^draw_[0-9]+\\.rds$")
guard_sbc(draws, cells, pri, function(row) dds[[row$cell]], label = "betaprior SBC outputs")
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
  for (k in c("equation", "design", "family", "level", "prior_type")) {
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
guard_stop(bad, "betaprior SBC priors, seeds and ranks")
guard_commit(draws, guard_allowed_commits(), "betaprior SBC outputs")
guard_commit(pri, guard_allowed_commits(), "betaprior SBC prior files")
guard_complete(vapply(draws, `[[`, "", "cell"), vapply(draws, `[[`, 1, "i"),
               stats::setNames(cells$n_draws, cells$cell), partial, "betaprior SBC draws")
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
  sbc_cells <- sbc_cells[sbc_cells$cell %in% vapply(pri, function(p) p$cell$cell, ""), ]
}
sbc_draws <- dplyr::bind_rows(lapply(draws, function(o) {
  th <- as.list(o$theta)
  names(th) <- sub("^b_(.*)_Intercept$", "\\1", names(th))
  row <- cells[cells$cell == o$cell, ]
  ci <- row$cell_index
  cbind(data.frame(cell = o$cell, equation = row$equation, design = row$design,
                   level = row$level, i = o$i,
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
           design_of = function(row) dds[[row$cell]], label = "betaprior second runs")
first_data <- stats::setNames(lapply(draws, `[[`, "data"),
                              vapply(draws, function(o) paste(o$cell, o$i), ""))
bad <- unlist(lapply(runs, function(o) {
  why <- character()
  f <- first_data[[paste(o$cell, o$i)]]
  if (!is.null(f) && !identical(as.numeric(f), as.numeric(o$data))) {
    why <- c(why, "data differ from the first run's")
  }
  c(if (length(why)) sprintf("%s draw %d: %s", o$cell, o$i, why), sbc_run_problems(o))
}))
guard_stop(bad, "betaprior second runs")
guard_commit(runs, guard_allowed_commits(), "betaprior second runs")
guard_complete(vapply(runs, `[[`, "", "cell"), vapply(runs, `[[`, 1, "i"),
               stats::setNames(cells$n_draws, cells$cell), partial, "betaprior second runs")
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
    dplyr::left_join(dplyr::select(cells, cell, equation, design, level, comparator),
                     by = "cell") |>
    dplyr::relocate(cell, equation, design, level, comparator, i, route, quantity)
}
thin <- dplyr::bind_rows(lapply(c(draws, runs), function(o) {
  if (is.null(o$thin)) return(NULL)
  dplyr::bind_rows(lapply(names(o$thin), function(r) {
    tag(o, cbind(route = r, j = seq_len(nrow(o$thin[[r]])), o$thin[[r]]))
  }))
}))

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
  partial = partial, L = part4_sbc_L, rules = part3_rules(), levels = betaprior_levels,
  width = betaprior_width, default_prior = betaprior_default, unchanged = unchanged,
  seed_offset = sbc2_seed_offset
)
tables <- list(
  beta_priors = beta_priors, unchanged = unchanged, scenarios = scenarios, avg = avg,
  eq = eq, fits = fits, weights = weights, datasets = datasets, priors = priors,
  sbc_cells = sbc_cells, sbc_draws = sbc_draws, sbc_diag = sbc_diag,
  sbc_ranks = sbc_ranks, sbc_nsec = sbc_nsec, sbc2_draws = sbc2_draws,
  sbc2_diag = sbc2_diag, sbc2_ranks = sbc2_ranks, sbc2_nsec = sbc2_nsec, paired = paired,
  meta = meta
)
dir.create(dirname(dest), recursive = TRUE, showWarnings = FALSE)
saveRDS(tables, dest)
saveRDS(thin, file.path(src, "betaprior_thin.rds"))
cat("pipeline datasets:", length(out), " SBC draws:", length(draws), " second runs:",
    length(runs), " SBC fit errors:", sum(sbc_draws$fit_error),
    sum(sbc2_draws$fit_error), "\n")
if (nrow(datasets)) {
  cat("datasets identical to the comparator's:", sum(datasets$stored_match, na.rm = TRUE),
      "of", sum(!is.na(datasets$stored_match)), "compared; unchanged equations as the",
      "comparator fitted them:", sum(datasets$comparator_match == "match"), "of",
      sum(datasets$comparator_match != "missing"), "compared\n")
}
print(table(avg$scenario[avg$rule == "none" & avg$route == "primary"]))
print(table(sbc_draws$cell))
print(table(sbc2_draws$cell))
