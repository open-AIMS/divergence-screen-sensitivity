# Collate the record refits (hpc/records-run.R; plan section 11).
#
#   Rscript analysis/records_collate.R [<task file> [<fetched directory> [<output>]]]
#
# Reads <fetched directory>/out/<id>_<tag>.rds (default ignore/records, fetched
# by `PART_DIR=records hpc/part3-hpc.sh fetch`) for every line of the task file
# (default hpc/records-tasks/records.txt), and writes a list of `runs` (one row
# per record and prior set), `eq`, `avg`, `diag`, `priors` (each equation's
# priors against the set's and against the stored fit's) and `meta` to the
# output (default data/records/records_tables.rds). The pilot is collated with
# hpc/records-tasks/pilot.txt to a file under ignore/.
#
# Stops if an output is missing; if a refit was not made at the production
# commit, with the seed the code gives, on the stored data and family; if an
# equation's priors are not the set's with the record's own entries in place;
# if an output is not its task's; if a table holds a column not known to be
# either a normalised concentration or free of concentrations; or if a text
# column holds anything but equation names and parameter labels.
args <- commandArgs(trailingOnly = TRUE)
task_file <- if (length(args) >= 1) args[1] else "hpc/records-tasks/records.txt"
src <- if (length(args) >= 2) args[2] else "ignore/records"
dest <- if (length(args) >= 3) args[3] else "data/records/records_tables.rds"
for (f in c("R/rules.R", "R/part3_sim.R", "R/guard.R", "R/records.R")) source(f)
rules <- part3_rules()
tasks <- utils::read.table(task_file, col.names = c("anon_id", "prior_type"),
                           stringsAsFactors = FALSE)
files <- mapply(function(id, pt) records_paths(src, id, pt)$out,
                tasks$anon_id, tasks$prior_type)
miss <- files[!file.exists(files)]
if (length(miss)) stop("not fetched: ", toString(basename(miss)), call. = FALSE)
outs <- lapply(files, readRDS)

problems <- character()
flag <- function(id, pt, what) {
  problems <<- c(problems, paste0(id, " ", pt, ": ", what))
}
paste_names <- function(v) paste(sort(unique(v)), collapse = ",")
runs <- do.call(rbind, Map(function(o, id, pt) {
  if (!identical(c(o$anon_id, o$prior_type), c(id, pt)) || o$index != records_index(id, pt)) {
    flag(id, pt, "the output is not this task's")
  }
  if (!identical(o$session$bayesnec_sha, guard_production_commit)) {
    flag(o$anon_id, o$prior_type, "not fitted at the production commit")
  }
  if (o$seed != records_seed(o$anon_id, o$prior_type)) {
    flag(o$anon_id, o$prior_type, "seed differs from the code")
  }
  if (!isTRUE(o$data_match)) flag(o$anon_id, o$prior_type, "data differ from the stored fit")
  if (!isTRUE(o$family_match)) flag(o$anon_id, o$prior_type, "family differs from the stored fit")
  pc <- o$prior_check
  if (any(pc$n_other_differ > 0) || !all(pc$supplied_kept)) {
    flag(o$anon_id, o$prior_type, "priors are not the set's with the record's own entries")
  }
  data.frame(
    anon_id = o$anon_id, prior_type = o$prior_type, index = o$index, seed = o$seed,
    stored_prior_type = o$stored_prior_type, same_set = o$prior_type == o$stored_prior_type,
    supplied = paste(o$supplied, collapse = ","),
    asymptote_observed = o$asymptote_observed, x_fit = o$x_fit,
    n_stored = length(o$models$stored), stored_failed = paste_names(o$models$stored_failed),
    n_attempted = length(o$models$attempted), failed = paste_names(o$models$failed),
    not_stored = paste_names(setdiff(o$models$attempted, o$models$stored)),
    not_attempted = paste_names(setdiff(o$models$stored, o$models$attempted)),
    n_substitutions = o$n_substitutions,
    n_refitted = length(o$refitted), refit_errors = paste_names(o$refit_errors),
    n_notes = o$n_notes, o$timing,
    bayesnec_sha = o$session$bayesnec_sha, finished = o$session$finished,
    stringsAsFactors = FALSE
  )
}, outs, tasks$anon_id, tasks$prior_type))
eq <- dplyr::bind_rows(lapply(outs, `[[`, "eq"))
avg <- dplyr::bind_rows(lapply(outs, `[[`, "avg"))
diag <- dplyr::bind_rows(lapply(outs, function(o) {
  cbind(anon_id = o$anon_id, prior_type = o$prior_type, o$diag_primary,
        stringsAsFactors = FALSE)
}))
priors <- dplyr::bind_rows(lapply(outs, function(o) {
  vs <- o$prior_vs_stored
  names(vs)[-1] <- paste0(names(vs)[-1], "_stored")
  cbind(anon_id = o$anon_id, prior_type = o$prior_type,
        merge(o$prior_check, vs, by = "model", all.x = TRUE), stringsAsFactors = FALSE)
}))

# Every column must be a normalised concentration or known to hold none.
summ <- c("p_cens", paste0("q", c("50", "025", "975")))
est_cols <- as.vector(outer(c("ne", "nsec", "ec10", "ec50", "ec50r"), summ, paste, sep = "_"))
safe <- c("anon_id", "prior_type", "route", "model", "stage", "n_div", "ndraws",
          "div_ratio", "max_rhat", "min_ess", "wi_full", "ne_type",
          paste0("pass_", rules$rule), "rule", "status", "n_eq", "n_pass",
          "weight_removed", "models_dropped", "seed", "draw_seed", "ne_nsec_share",
          est_cols)
safe_tab <- list(
  eq = safe, avg = safe,
  runs = c("anon_id", "prior_type", "index", "seed", "stored_prior_type", "same_set",
           "supplied", "asymptote_observed", "x_fit", "n_stored", "stored_failed",
           "n_attempted", "failed", "not_stored", "not_attempted", "n_substitutions",
           "n_refitted", "refit_errors", "n_notes", "fit_s", "refit_s", "average_s",
           "new_programs", "bayesnec_sha", "finished"),
  diag = c("anon_id", "prior_type", "model", "n_div", "ndraws", "max_rhat", "min_ess",
           "wi_full", "adapt_delta", "max_treedepth", "iter", "warmup", "thin", "sample_s",
           "div_ratio"),
  priors = c("anon_id", "prior_type", "model", "n_entries", "n_supplied", "supplied_kept",
             "n_other_differ", "n_differ_stored", "differ_stored")
)
for (nm in names(safe_tab)) {
  unknown <- setdiff(names(get(nm)), safe_tab[[nm]])
  if (length(unknown)) problems <- c(problems, paste0(nm, ": unknown columns ", toString(unknown)))
}
# These text columns may hold only equation names and parameter labels.
name_cols <- list(runs = c("supplied", "stored_failed", "failed", "not_stored", "not_attempted",
                           "refit_errors"), priors = "differ_stored")
for (nm in names(name_cols)) {
  for (cl in name_cols[[nm]]) {
    v <- get(nm)[[cl]]
    if (any(!is.na(v) & !grepl("^[a-z0-9_/;,]*$", v))) {
      problems <- c(problems, paste0(nm, "$", cl, ": text other than names"))
    }
  }
}
if (length(problems)) stop(paste(problems, collapse = "\n"), call. = FALSE)

dir.create(dirname(dest), recursive = TRUE, showWarnings = FALSE)
saveRDS(list(runs = runs, eq = eq, avg = avg, diag = diag, priors = priors,
             meta = list(task_file = task_file, n = nrow(runs), date = format(Sys.Date()))),
        dest)
cat("Wrote", dest, ":", nrow(runs), "refits,", nrow(eq), "equation rows,", nrow(avg),
    "average rows\n")
