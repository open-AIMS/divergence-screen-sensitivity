# Drivers of the Part 3 tasks. One dataset is simulated, fitted with the
# decline set, its failing equations refitted, and both routes averaged under
# every rule of part3_rules(), in one pass. Fits are kept on scratch under
# <root>/fits/<scenario>/ and the result under <root>/out/<scenario>/; a dataset
# whose result exists is skipped.

#' Paths of one dataset's files
#' @noRd
part3_paths <- function(root, scenario, rep) {
  stem <- sprintf("rep_%03d", rep)
  list(
    fit_primary = file.path(root, "fits", scenario, paste0(stem, "_primary.rds")),
    fit_refit = file.path(root, "fits", scenario, paste0(stem, "_refit.rds")),
    out = file.path(root, "out", scenario, paste0(stem, ".rds"))
  )
}

#' Fixed priors of a scenario, stored once
#' @noRd
part3_scenario_priors <- function(spec, design, root) {
  path <- file.path(root, "priors", paste0(spec$scenario, ".rds"))
  prior <- suppressMessages(part3_priors(spec, design))
  if (!file.exists(path)) part2_save(prior, path)
  prior
}

#' Link the compiled programs of the pilot into a task's own cache
#'
#' cmdstanr replaces a program by deleting and copying it, so a recompile in
#' the task cannot alter the pilot's files.
#' @noRd
part3_seed_cache <- function(seed_dir, cache_dir) {
  if (!dir.exists(seed_dir) || !nzchar(seed_dir)) return(invisible(0L))
  if (identical(normalizePath(seed_dir), normalizePath(cache_dir))) {
    return(invisible(0L))
  }
  files <- list.files(seed_dir)
  todo <- files[!file.exists(file.path(cache_dir, files))]
  for (f in todo) {
    ok <- suppressWarnings(file.link(file.path(seed_dir, f), file.path(cache_dir, f)))
    if (!ok) file.copy(file.path(seed_dir, f), cache_dir, copy.date = TRUE)
  }
  invisible(length(todo))
}

#' Fit, refit and average one dataset of a Part 3 scenario
#'
#' @param extra `NULL`, or a function of the fitted sets of both routes and
#'   their averages that returns further fields for the output; the averages
#'   then also hold each equation's pointwise LOO elpd (`lpd`).
#' @noRd
part3_run_rep <- function(spec, design, rep, root, prior, cores = 4,
                          rules = part3_rules(), extra = NULL) {
  p <- part3_paths(root, spec$scenario, rep)
  if (file.exists(p$out)) return(invisible("skipped"))
  seed <- part2_seed(spec, rep)
  data <- part3_simulate(spec, design, rep)
  fit_design <- list(fit_request = list(prior_type = spec$prior_type))
  fit1 <- part2_timed(function() {
    if (part3_by_family(spec)) {
      part3_bnec_family(data, prior, seed, spec, cores)
    } else {
      part2_bnec(data, "decline", prior, seed, fit_design, cores)
    }
  })
  part2_save(fit1$value, p$fit_primary)
  diag1 <- part2_diagnostics(fit1$value)
  failed <- diag1$model[part2_fails_p0125(diag1)]
  ref <- part2_timed(function() part2_refit_set(fit1$value, failed, seed, cores))
  if (length(ref$value$refitted)) part2_save(ref$value$set, p$fit_refit)
  t0 <- proc.time()[["elapsed"]]
  keep_lpd <- !is.null(extra)
  routes <- list(primary = part2_average_fit(
    fit1$value, part3_avg_seeds(spec, rep, 1, rules), cores, rules, keep_lpd
  ))
  routes$primary$eq$stage <- "primary"
  if (length(ref$value$refitted)) {
    routes$refit <- part2_average_fit(
      ref$value$set, part3_avg_seeds(spec, rep, 2, rules), cores, rules, keep_lpd
    )
    routes$refit$eq$stage <- ifelse(routes$refit$eq$model %in% ref$value$refitted,
                                    "refit", "primary")
  } else {
    # With nothing refitted the refit route is the primary set.
    routes$refit <- routes$primary
  }
  bind <- function(part) {
    dplyr::bind_rows(lapply(names(routes), function(r) {
      cbind(route = r, routes[[r]][[part]], stringsAsFactors = FALSE)
    }))
  }
  out <- list(
    arm = "C", scenario = spec$scenario, rep = rep, seed = seed,
    data_seed = part3_data_seed(spec, rep), spec = spec,
    truth = part2_truth_all(spec), data = data,
    diag_primary = diag1, refitted = ref$value$refitted,
    refit_errors = ref$value$errors,
    eq = bind("eq"), avg = bind("avg"),
    notes = unique(unlist(lapply(routes, `[[`, "notes"))),
    timing = data.frame(fit_s = fit1$elapsed_s, refit_s = ref$elapsed_s,
                        average_s = proc.time()[["elapsed"]] - t0,
                        new_programs = fit1$new_programs + ref$new_programs),
    session = part2_session()
  )
  if (!is.null(extra)) {
    sets <- list(primary = fit1$value,
                 refit = if (length(ref$value$refitted)) ref$value$set else fit1$value)
    out <- c(out, extra(sets, routes))
  }
  part2_save(out, p$out)
  invisible("done")
}

#' Average Part 2's arm B fits again under every rule of part3_rules()
#'
#' Reads the stored fits of one dataset and writes both routes to
#' <out_root>/armB_rules/<scenario>/rep_NNN.rds.
#' @noRd
part3_reaverage_b <- function(spec, rep, part2_root, out_root, cores = 4,
                              rules = part3_rules()) {
  p <- part2_paths(part2_root, spec$scenario, rep)
  out_path <- file.path(out_root, "armB_rules", spec$scenario,
                        sprintf("rep_%03d.rds", rep))
  if (file.exists(out_path)) return(invisible("skipped"))
  t0 <- proc.time()[["elapsed"]]
  s_ref <- readRDS(p$sum_refit)
  routes <- list(primary = part2_average_fit(
    readRDS(p$fit_primary), part3_avg_seeds(spec, rep, 1, rules), cores, rules
  ))
  routes$primary$eq$stage <- "primary"
  if (length(s_ref$refitted)) {
    routes$refit <- part2_average_fit(
      readRDS(p$fit_refit), part3_avg_seeds(spec, rep, 2, rules), cores, rules
    )
    routes$refit$eq$stage <- ifelse(routes$refit$eq$model %in% s_ref$refitted,
                                    "refit", "primary")
  } else {
    routes$refit <- routes$primary
  }
  bind <- function(part) {
    dplyr::bind_rows(lapply(names(routes), function(r) {
      cbind(route = r, routes[[r]][[part]], stringsAsFactors = FALSE)
    }))
  }
  out <- list(arm = "B", scenario = spec$scenario, rep = rep,
              seed = part2_seed(spec, rep), truth = part2_truth_all(spec),
              refitted = s_ref$refitted, eq = bind("eq"), avg = bind("avg"),
              seconds = proc.time()[["elapsed"]] - t0, session = part2_session())
  part2_save(out, out_path)
  invisible("done")
}
