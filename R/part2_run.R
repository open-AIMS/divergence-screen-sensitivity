# Drivers of the Part 2 fitting tasks. Each replicate writes its fits under
# `<root>/fits/<scenario>/` and a small summary under `<root>/summary/<scenario>/`.
# A replicate whose summary already exists is skipped, so a task that reached
# its time limit can be submitted again and continues where it stopped.

#' Save an object so that a killed task never leaves a partial file
#' @noRd
part2_save <- function(object, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  tmp <- paste0(path, ".tmp", Sys.getpid())
  saveRDS(object, tmp)
  if (!file.rename(tmp, path)) stop("could not write ", path, call. = FALSE)
  invisible(path)
}

#' Paths of one replicate's files
#' @noRd
part2_paths <- function(root, scenario, rep) {
  stem <- sprintf("rep_%03d", rep)
  list(
    fit_primary = file.path(root, "fits", scenario, paste0(stem, "_primary.rds")),
    fit_refit = file.path(root, "fits", scenario, paste0(stem, "_refit.rds")),
    sum_primary = file.path(root, "summary", scenario, paste0(stem, "_primary.rds")),
    sum_refit = file.path(root, "summary", scenario, paste0(stem, "_refit.rds"))
  )
}

#' Fixed priors of a scenario, stored once beside the summaries
#' @noRd
part2_scenario_priors <- function(spec, design, root) {
  path <- file.path(root, "priors", paste0(spec$scenario, ".rds"))
  prior <- suppressMessages(part2_priors(spec, design))
  if (!file.exists(path)) part2_save(prior, path)
  prior
}

#' Session details stored with each summary
#' @noRd
part2_session <- function() {
  d <- utils::packageDescription("bayesnec")
  list(bayesnec = d$Version, bayesnec_sha = d$RemoteSha,
       brms = as.character(utils::packageVersion("brms")),
       cmdstan = tryCatch(cmdstanr::cmdstan_version(), error = function(e) NA),
       R = as.character(getRversion()), host = Sys.info()[["nodename"]],
       job = Sys.getenv("SLURM_JOB_ID"), task = Sys.getenv("SLURM_ARRAY_TASK_ID"),
       provenance = if (file.exists("PROVENANCE")) readLines("PROVENANCE"),
       finished = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"))
}

#' Fit, time and record cache use for one call
#' @noRd
part2_timed <- function(expr_fun) {
  cache <- getOption("cmdstanr_write_stan_file_dir")
  before <- part2_programs(cache)
  t0 <- proc.time()[["elapsed"]]
  out <- expr_fun()
  list(value = out, elapsed_s = proc.time()[["elapsed"]] - t0,
       new_programs = part2_new_programs(before, part2_programs(cache)))
}

#' Arm A: fit nec4param to one replicate, and refit it where it fails p0125
#' @noRd
part2_run_a <- function(spec, design, rep, root, prior, cores = 4) {
  p <- part2_paths(root, spec$scenario, rep)
  if (file.exists(p$sum_primary)) return(invisible("skipped"))
  seed <- part2_seed(spec, rep)
  data <- part2_simulate(spec, design, rep)
  levels <- unique(data$conc)
  fit1 <- part2_timed(function() {
    part2_bnec(data, "nec4param", prior, seed, design, cores)
  })
  part2_save(fit1$value, p$fit_primary)
  s1 <- part2_summarise_fit(fit1$value, levels)
  stages <- list(primary = s1)
  timing <- data.frame(stage = "primary", elapsed_s = fit1$elapsed_s,
                       new_programs = fit1$new_programs)
  if (part2_fails_p0125(s1$eq)) {
    fit2 <- part2_timed(function() part2_refit(fit1$value, seed, cores))
    part2_save(fit2$value, p$fit_refit)
    s2 <- part2_summarise_fit(fit2$value, levels)
    stages$refit <- s2
    timing <- rbind(timing, data.frame(stage = "refit", elapsed_s = fit2$elapsed_s,
                                       new_programs = fit2$new_programs))
  }
  bind <- function(part) {
    do.call(rbind, lapply(names(stages), function(st) {
      x <- stages[[st]][[part]]
      if (is.null(x)) return(NULL)
      cbind(stage = st, x, stringsAsFactors = FALSE)
    }))
  }
  out <- list(
    arm = "A", scenario = spec$scenario, rep = rep, seed = seed,
    spec = spec, truth = part2_truth(spec), data = data,
    eq = bind("eq"), est = bind("est"), necbeta = bind("necbeta"),
    stancode_md5 = lapply(stages, `[[`, "stancode_md5"),
    timing = timing, session = part2_session()
  )
  part2_save(out, p$sum_primary)
  invisible("done")
}

#' Arm B: fit the set to one replicate
#' @noRd
part2_run_b <- function(spec, design, rep, root, prior, cores = 4,
                        model = "decline") {
  p <- part2_paths(root, spec$scenario, rep)
  if (file.exists(p$sum_primary)) return(invisible("skipped"))
  seed <- part2_seed(spec, rep)
  data <- part2_simulate(spec, design, rep)
  fit <- part2_timed(function() part2_bnec(data, model, prior, seed, design, cores))
  part2_save(fit$value, p$fit_primary)
  t0 <- proc.time()[["elapsed"]]
  s <- part2_summarise_fit(fit$value, unique(data$conc))
  s$eq$stage <- "primary"
  out <- list(
    arm = "B", route = "primary", scenario = spec$scenario, rep = rep,
    seed = seed, spec = spec, truth = part2_truth(spec), data = data,
    eq = s$eq, est = s$est, necbeta = s$necbeta,
    stancode_md5 = s$stancode_md5,
    failed_models = attr(fit$value, "bnec_record")$attempted[
      !attr(fit$value, "bnec_record")$attempted %in% s$eq$model],
    timing = data.frame(stage = "primary", elapsed_s = fit$elapsed_s,
                        new_programs = fit$new_programs,
                        summary_s = proc.time()[["elapsed"]] - t0),
    session = part2_session()
  )
  part2_save(out, p$sum_primary)
  invisible("done")
}

#' Arm B refit route: refit the equations of a stored set that fail p0125
#' @noRd
part2_run_b_refit <- function(spec, design, rep, root, cores = 4) {
  p <- part2_paths(root, spec$scenario, rep)
  if (file.exists(p$sum_refit)) return(invisible("skipped"))
  if (!file.exists(p$sum_primary)) {
    stop("no primary summary for ", spec$scenario, " replicate ", rep,
         call. = FALSE)
  }
  prim <- readRDS(p$sum_primary)
  fit <- readRDS(p$fit_primary)
  failed <- prim$eq$model[part2_fails_p0125(prim$eq)]
  res <- part2_timed(function() {
    part2_refit_set(fit, failed, prim$seed, cores)
  })
  t0 <- proc.time()[["elapsed"]]
  if (length(res$value$refitted)) {
    part2_save(res$value$set, p$fit_refit)
    s <- part2_summarise_fit(res$value$set, unique(prim$data$conc))
    s$eq$stage <- ifelse(s$eq$model %in% res$value$refitted, "refit", "primary")
  } else {
    s <- prim[c("eq", "est", "necbeta", "stancode_md5")]
  }
  out <- list(
    arm = "B", route = "refit", scenario = spec$scenario, rep = rep,
    seed = prim$seed, spec = spec, truth = prim$truth, data = prim$data,
    eq = s$eq, est = s$est, necbeta = s$necbeta,
    stancode_md5 = s$stancode_md5,
    refitted = res$value$refitted, refit_errors = res$value$errors,
    timing = data.frame(stage = "refit", elapsed_s = res$elapsed_s,
                        new_programs = res$new_programs,
                        summary_s = proc.time()[["elapsed"]] - t0),
    session = part2_session()
  )
  part2_save(out, p$sum_refit)
  invisible("done")
}
