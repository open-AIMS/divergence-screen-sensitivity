# Collate the refits of plan section 11 (recfit).
#
#   Rscript analysis/recfit_collate.R [<fetched directory> [<output file>]] [--partial]
#
# Reads the files fetched by `PART_DIR=recfit hpc/part3-hpc.sh fetch` (by
# default into ignore/recfit/): out/<scenario>/rep_NNN.rds, sbc/priors/<cell>.rds,
# sbc/out/<cell>/draw_NNN.rds (first runs) and sbc/second/<cell>/draw_NNN.rds
# (second runs). Writes (by default) data/recfit/recfit_tables.rds, a list of
# - `scenarios` (with truths), `avg`, `eq` and `fits`: every stored
#   model-average dataset of Parts 2-4 and the log-axis refit, averaged again
#   with `ecxll5` refitted, as in Parts 3 and 4, with the fit and data seeds
#   of each dataset in `fits`; `ecxll5`: the `ecxll5` fits by
#   dataset and route; `stored_ecxll5`: the stored `ecxll5` diagnostics, one
#   row per dataset and route where it fitted; `inputs`: the commit of the
#   stored fits and of each `ecxll5` refit read;
# - `sbc_cells`, `sbc_draws`, `sbc_diag`, `sbc_ranks` and `sbc_nsec`: the first
#   runs of the refitted SBC cells, as in Part 5, with the data, fit and prior
#   seeds of each draw in `sbc_draws`; `sbc2_draws`, `sbc2_diag`,
#   `sbc2_ranks` and `sbc2_nsec`: their second runs, as in data/sbc2/;
#   `prior_compare`: whether each rebuilt prior file repeats the stored one;
# - `meta`.
# Every table of fits has a `prior_type` column. Stops if an output differs
# from the current definitions (scenario, truth, seeds, data), was not made at
# the production bayesnec commit, read stored fits at another commit than the
# stored one, or if a scenario or cell lacks datasets or draws (R/guard.R); the
# superseded concentration-axis scenarios are expected to have none.
# `--partial` (pilots only) reports incomplete cells instead of stopping.
args <- commandArgs(trailingOnly = TRUE)
partial <- "--partial" %in% args
args <- args[args != "--partial"]
src <- if (length(args) >= 1) args[1] else "ignore/recfit"
dest <- if (length(args) >= 2) args[2] else "data/recfit/recfit_tables.rds"
for (f in c("R/simulate.R", "R/rules.R", "R/part2_fit.R", "R/part2_average.R",
            "R/part3_sim.R", "R/part4_sim.R", "R/part4_sbc.R", "R/part4_score.R",
            "R/part5_sbc.R", "R/logaxis.R", "R/dense.R", "R/priorset.R", "R/sbc2.R",
            "R/guard.R", "R/recfit.R")) {
  source(f)
}
design <- part2_read_design("data/part2/design.rds")
read_all <- function(dir, pattern) {
  files <- list.files(dir, pattern = pattern, recursive = TRUE, full.names = TRUE)
  lapply(files, readRDS)
}

# Model-average datasets
sc <- recfit_scenarios(design)
tr <- t(vapply(sc$scenario, function(s) part2_truth_all(recfit_scenario(design, s)),
               numeric(4)))
colnames(tr) <- paste0("truth_", colnames(tr))
scenarios <- cbind(sc, as.data.frame(tr), row.names = NULL)
new <- read_all(file.path(src, "out"), "^rep_[0-9]+\\.rds$")
# guard_outputs() checks the seeds only where an output records them.
if (any(vapply(new, function(o) is.null(o$seed) || is.null(o$data_seed), logical(1)))) {
  stop("recfit outputs without their fit or data seed", call. = FALSE)
}
guard_outputs(new, scenarios, function(s, rep) recfit_simulate(s, design, rep),
              label = "recfit outputs")
guard_commit(new, guard_allowed_commits(), "recfit outputs")
roles <- c("ecxll5_primary", "ecxll5_refit", "stored")
if (any(vapply(new, function(o) !identical(sort(o$inputs$role), roles), logical(1)))) {
  stop("recfit outputs without one record of each kind of fit they read", call. = FALSE)
}
inputs <- dplyr::bind_rows(lapply(new, function(o) {
  cbind(scenario = o$scenario, rep = o$rep, o$inputs[, c("role", "bayesnec_sha")],
        stringsAsFactors = FALSE)
}))
as_out <- function(d) {
  lapply(seq_len(nrow(d)), function(j) {
    list(scenario = d$scenario[j], rep = d$rep[j],
         session = list(bayesnec_sha = d$bayesnec_sha[j]))
  })
}
# The stored fits were made at the stored commit; the ecxll5 refits at the
# production commit.
guard_commit(as_out(inputs[inputs$role == "stored", ]), guard_allowed_commits(stored = TRUE),
             "recfit: stored fits read")
guard_commit(as_out(inputs[inputs$role != "stored", ]), guard_allowed_commits(),
             "recfit: refits of ecxll5 read")
# The superseded concentration-axis cells are not refitted (plan section 11).
todo <- sc[!sc$superseded, ]
guard_complete(vapply(new, `[[`, "", "scenario"), vapply(new, `[[`, 1, "rep"),
               stats::setNames(todo$n_datasets, todo$scenario), partial, "recfit datasets")
tag <- function(x, d) {
  if (is.null(d) || !NROW(d)) return(NULL)
  cbind(scenario = x$scenario, rep = x$rep, d, stringsAsFactors = FALSE)
}
avg <- dplyr::bind_rows(lapply(new, function(x) tag(x, x$avg)))
eq <- dplyr::bind_rows(lapply(new, function(x) tag(x, x$eq)))
ecxll5 <- dplyr::bind_rows(lapply(new, function(x) tag(x, x$ecxll5)))
# The stored ecxll5 of each dataset and route; a route without a row lost it.
stored_ecxll5 <- dplyr::bind_rows(lapply(new, function(x) tag(x, x$stored_ecxll5)))
guard_avg_seeds(avg, scenarios, "recfit averages")
guard_rules(eq, label = "recfit verdicts")
fits <- dplyr::bind_rows(lapply(new, function(x) {
  data.frame(scenario = x$scenario, rep = x$rep, seed = x$seed, data_seed = x$data_seed,
             stored_refitted = paste(x$stored_refitted, collapse = ","),
             refitted = paste(x$refitted, collapse = ","),
             fit_s = x$timing$fit_s, ecxll5_s = x$timing$ecxll5_s,
             average_s = x$timing$average_s, stringsAsFactors = FALSE)
}))

# SBC cells refitted in full
cells <- recfit_sbc_cells(design)
dds <- lapply(stats::setNames(seq_len(nrow(cells)), cells$cell),
              function(k) sbc2_design(design, cells[k, ]))
pri <- read_all(file.path(src, "sbc", "priors"), "\\.rds$")
first <- read_all(file.path(src, "sbc", "out"), "^draw_[0-9]+\\.rds$")
second <- read_all(file.path(src, "sbc", "second"), "^draw_[0-9]+\\.rds$")
guard_commit(pri, guard_allowed_commits(), "recfit SBC prior files", ecxll5_cells = cells$cell)
guard_sbc(first, cells, pri, function(row) dds[[row$cell]], label = "recfit SBC first runs")
guard_commit(first, guard_allowed_commits(), "recfit SBC first runs",
             ecxll5_cells = cells$cell)
guard_sbc2(second, cells,
           prior_file = function(row) file.path(src, "sbc", "priors", paste0(row$cell, ".rds")),
           design_of = function(row) dds[[row$cell]], label = "recfit SBC second runs")
guard_commit(second, guard_allowed_commits(), "recfit SBC second runs",
             ecxll5_cells = cells$cell)
n_draws <- stats::setNames(cells$n_draws, cells$cell)
guard_complete(vapply(first, `[[`, "", "cell"), vapply(first, `[[`, 1, "i"), n_draws,
               partial, "recfit SBC first runs")
guard_complete(vapply(second, `[[`, "", "cell"), vapply(second, `[[`, 1, "i"), n_draws,
               partial, "recfit SBC second runs")
prior_compare <- dplyr::bind_rows(lapply(pri, `[[`, "stored_compare"))
sbc_cells <- dplyr::bind_rows(lapply(pri, function(p) {
  ps <- p$prior_summary[p$prior_summary$source == "user", ]
  data.frame(cell = p$cell$cell, equation = p$cell$equation, design = p$cell$design,
             priors = paste0(ifelse(nzchar(ps$nlpar), ps$nlpar, ps$class), " ~ ",
                             ps$prior, ifelse(nzchar(ps$ub), paste0(" [", ps$lb, ", ",
                                                                   ps$ub, "]"), ""),
                             collapse = "; "),
             min_prior_ess = min(p$ess), stringsAsFactors = FALSE)
}))
if (nrow(sbc_cells)) {
  sbc_cells <- dplyr::left_join(
    sbc_cells, cells[, c("cell", "source", "family", "scale", "cell_index")], by = "cell"
  )
}
stag <- function(o, d) {
  if (is.null(d) || !NROW(d)) return(NULL)
  cbind(cell = o$cell, equation = o$equation, design = o$design, i = o$i,
        as.data.frame(d), stringsAsFactors = FALSE)
}
sbc_draws <- dplyr::bind_rows(lapply(first, function(o) {
  th <- as.list(o$theta)
  names(th) <- sub("^b_(.*)_Intercept$", "\\1", names(th))
  ci <- cells$cell_index[cells$cell == o$cell]
  cbind(data.frame(cell = o$cell, equation = o$equation, design = o$design,
                   source = o$source, i = o$i,
                   seed_data = part4_sbc_seeds(ci, o$i)[["data"]],
                   seed_fit = part4_sbc_seeds(ci, o$i)[["fit"]], seed_prior = 9e8 + ci,
                   flat = o$flags[["flat"]],
                   rising = o$flags[["rising"]], fit_error = !is.null(o$error),
                   refit_error = !is.null(o$refit_error), seconds = o$seconds,
                   stored_data_match = o$stored_data_match,
                   stored_data_max_diff = o$stored_data_max_diff,
                   stored_theta_match = o$stored_theta_match,
                   step_share = part4_step_share(o$data, dds[[o$cell]]$conc),
                   stringsAsFactors = FALSE),
        as.data.frame(th))
}))
nsec_of <- function(o) {
  if (is.null(o$nsec_ref)) return(NULL)
  stag(o, data.frame(route = names(o$nsec_ref), nsec_ref = unname(o$nsec_ref),
                     o$nsec_check, row.names = NULL))
}
sbc_diag <- dplyr::bind_rows(lapply(first, function(o) stag(o, o$diag)))
sbc_ranks <- dplyr::bind_rows(lapply(first, function(o) stag(o, o$ranks)))
sbc_nsec <- dplyr::bind_rows(lapply(first, nsec_of))
sbc2_draws <- dplyr::bind_rows(lapply(second, function(o) {
  data.frame(cell = o$cell, equation = o$equation, design = o$design, source = o$source,
             i = o$i, seed_data = o$seeds[["data"]], seed_first = o$seeds[["fit"]],
             seed_second = o$seeds[["second"]], data_match = o$data_match,
             theta_match = o$theta_match, fit_error = !is.null(o$error),
             seconds = o$seconds, stringsAsFactors = FALSE)
}))
if (nrow(sbc2_draws) && !all(sbc2_draws$data_match %in% TRUE & sbc2_draws$theta_match %in% TRUE)) {
  stop("second runs whose data or true values differ from their first run's", call. = FALSE)
}
sbc2_diag <- dplyr::bind_rows(lapply(second, function(o) stag(o, o$diag)))
sbc2_ranks <- dplyr::bind_rows(lapply(second, function(o) stag(o, o$ranks)))
sbc2_nsec <- dplyr::bind_rows(lapply(second, nsec_of))

sessions <- c(lapply(new, `[[`, "session"), lapply(first, `[[`, "session"),
              lapply(second, `[[`, "session"))
meta <- list(
  n_pipe = length(new), n_first = length(first), n_second = length(second),
  bayesnec_sha = unique(vapply(sessions, function(s) {
    if (is.null(s$bayesnec_sha)) NA_character_ else s$bayesnec_sha
  }, "")),
  provenance = unique(unlist(lapply(sessions, function(s) {
    grep("^compendium_commit", s$provenance, value = TRUE)
  }))),
  hosts = table(vapply(sessions, function(s) s$host, "")),
  stored_commit = guard_stored_commit, production_commit = guard_production_commit,
  sigma_prior = part4_sigma_prior, L = part4_sbc_L, seed_offset = sbc2_seed_offset,
  rules = part3_rules()
)
dir.create(dirname(dest), recursive = TRUE, showWarnings = FALSE)
saveRDS(add_prior_type(list(scenarios = scenarios, avg = avg, eq = eq, fits = fits,
                            ecxll5 = ecxll5, stored_ecxll5 = stored_ecxll5,
                            inputs = inputs, sbc_cells = sbc_cells,
                            sbc_draws = sbc_draws, sbc_diag = sbc_diag,
                            sbc_ranks = sbc_ranks, sbc_nsec = sbc_nsec,
                            sbc2_draws = sbc2_draws, sbc2_diag = sbc2_diag,
                            sbc2_ranks = sbc2_ranks, sbc2_nsec = sbc2_nsec,
                            prior_compare = prior_compare, meta = meta), design),
        dest)
cat("datasets:", length(new), " SBC first runs:", length(first), " second runs:",
    length(second), "\n")
if (nrow(ecxll5)) {
  print(stats::aggregate(cbind(fitted, refitted) ~ route, ecxll5, sum))
}
if (nrow(prior_compare)) print(prior_compare)
