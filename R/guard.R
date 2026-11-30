# Guards that every collate script runs before it writes a table: each output
# must have been fitted under the current definition of its scenario or SBC
# cell. A check is made wherever the output stores what it needs: the scenario
# fields and prior set (`spec`), the true values, the seeds and the simulated
# data, which is rebuilt from the current definition and compared.

#' Fields of a scenario compared with an output's stored `spec`
#' @noRd
guard_fields <- c("index", "data_index", "prior_type", "offset", "truth_model", "top",
                  "bot", "beta", "nec", "ec50", "sigma", "shape", "trials", "levels",
                  "n_rep", "family", "x_fit", "design")

#' Whether two stored values agree, treating NA and NULL as equal
#' @noRd
guard_same <- function(a, b) {
  if (is.null(a) || is.null(b)) return(is.null(a) && is.null(b))
  if (length(a) != length(b)) return(FALSE)
  if (all(is.na(a)) && all(is.na(b))) return(TRUE)
  if (is.numeric(a) && is.numeric(b)) return(isTRUE(all.equal(a, b, check.attributes = FALSE)))
  identical(as.character(a), as.character(b))
}

#' Whether two vectors of seeds are equal
#'
#' Exact, unlike `guard_same()`, whose relative tolerance lets seeds near 1e9
#' differ by about ten.
#' @noRd
guard_same_seed <- function(a, b) {
  a <- as.numeric(a)
  b <- as.numeric(b)
  length(a) == length(b) && !anyNA(a) && !anyNA(b) && all(abs(a - b) < 0.5)
}

#' Stop with the list of outputs that differ from the current definitions
#' @noRd
guard_stop <- function(bad, label) {
  if (!length(bad)) return(invisible(TRUE))
  stop(label, ": ", length(bad), " outputs differ from the current definitions:\n",
       paste(utils::head(bad, 20), collapse = "\n"), call. = FALSE)
}

#' The `bayesnec` commit of the production runs (plan section 11)
#'
#' The commit with the fix of #600, on the local `release-3.0.0` branch.
#' `hpc/part3-paths.sh` names the same commit for the HPC library.
#' @noRd
guard_production_commit <- "d7dc65e81876b3bf5e8e6a8635cfcf30aa4e534d"

#' The commit of the stored results of Parts 2-5 and the log-axis refit
#' @noRd
guard_stored_commit <- "bd160b834d6f3b9343c470ff1c4b3a76af917c40"

#' Whether the stored `ecxll5` SBC cells have been replaced by the refits of
#' plan section 11
#'
#' While TRUE, the draws and prior files of `guard_ecxll5_cells` made at the
#' stored commit are refused by `guard_commit()` and left out of the Part 4
#' and log-axis tables by `guard_drop_ecxll5()`; their refits are collated in
#' data/recfit/.
#' @noRd
guard_ecxll5_refitted <- TRUE

#' The stored `ecxll5` SBC cells that plan section 11 refits in full
#'
#' The concentration-axis cells of Part 4's geometric designs are superseded
#' and not refitted, so they are not listed.
#' @noRd
guard_ecxll5_cells <- c("R15_r2_p70__ecxll5", "geo_r3_p70_log__ecxll5",
                        "geo_r3_full_log__ecxll5")

#' The cell of an SBC output or prior file
#' @noRd
guard_cell_of <- function(o) if (is.data.frame(o$cell)) o$cell$cell else o$cell

#' Leave out the stored outputs of the refitted `ecxll5` cells
#'
#' While `guard_ecxll5_refitted` is TRUE, drops the outputs or prior files of
#' `guard_ecxll5_cells` made at the stored commit, with a message.
#' @noRd
guard_drop_ecxll5 <- function(outputs, label = "outputs") {
  if (!guard_ecxll5_refitted || !length(outputs)) return(outputs)
  drop <- vapply(outputs, function(o) {
    cl <- guard_cell_of(o)
    sha <- o$session$bayesnec_sha
    !is.null(cl) && cl %in% guard_ecxll5_cells && length(sha) == 1L &&
      isTRUE(nchar(sha) >= 7L && startsWith(guard_stored_commit, sha))
  }, logical(1))
  if (any(drop)) {
    message(label, ": ", sum(drop), " left out of ",
            paste(unique(vapply(outputs[drop], guard_cell_of, "")), collapse = ", "),
            ", whose refits are in data/recfit/")
  }
  outputs[!drop]
}

#' The cells `guard_drop_ecxll5()` leaves out, among `cells`
#' @noRd
guard_ecxll5_dropped <- function(cells) {
  if (guard_ecxll5_refitted) intersect(cells, guard_ecxll5_cells) else character()
}

#' Commits an analysis accepts
#'
#' @param stored TRUE for the stored results of Parts 2-5 and the log-axis
#'   refit, which accept the stored commit alone: a task of theirs run again
#'   uses the bd160b83 library that `hpc/part3-paths.sh` gives their
#'   directories.
#' @noRd
guard_allowed_commits <- function(stored = FALSE) {
  if (stored) return(guard_stored_commit)
  guard_production_commit[!is.na(guard_production_commit)]
}

#' Stop on outputs fitted at a `bayesnec` commit outside the allow-list
#'
#' Reads the commit each output's `session` records; SBC prior files and the
#' fits a stacking task reads are checked the same way. A hash shorter than
#' seven characters, or none, is refused. With `ecxll5_cells`, outputs of
#' those cells that are also in `guard_ecxll5_cells` may carry the stored
#' commit only while `guard_ecxll5_refitted` is FALSE.
#' @param outputs A list of outputs or prior files, each with
#'   `session$bayesnec_sha`.
#' @param allowed Full or abbreviated commit hashes, seven characters or more.
#' @noRd
guard_commit <- function(outputs, allowed, label = "outputs", ecxll5_cells = character()) {
  if (!length(allowed) && length(outputs)) {
    stop(label, ": no bayesnec commit is allowed yet; set guard_production_commit ",
         "in R/guard.R", call. = FALSE)
  }
  if (any(nchar(allowed) < 7L)) stop("an allowed commit is shorter than 7 characters")
  sha <- vapply(outputs, function(o) {
    v <- o$session$bayesnec_sha
    if (is.null(v) || !length(v) || is.na(v)) NA_character_ else as.character(v)
  }, "")
  name <- vapply(outputs, function(o) {
    nm <- if (!is.null(o$scenario)) o$scenario else guard_cell_of(o)
    paste(c(nm, if (!is.null(o$rep)) o$rep else o$i), collapse = " ")
  }, "")
  refused <- intersect(ecxll5_cells, guard_ecxll5_cells)
  ok <- vapply(seq_along(sha), function(j) {
    if (is.na(sha[j]) || nchar(sha[j]) < 7L) return(FALSE)
    allow <- allowed
    cl <- guard_cell_of(outputs[[j]])
    if (guard_ecxll5_refitted && !is.null(cl) && cl %in% refused) {
      allow <- setdiff(allow, guard_stored_commit)
    }
    any(startsWith(sha[j], allow) | startsWith(allow, sha[j]))
  }, logical(1))
  guard_stop(sprintf("%s: bayesnec %s", name[!ok], sha[!ok]), label)
  invisible(length(outputs))
}

#' Stop when the outputs of a cell are not the specified set
#'
#' Each name must have outputs numbered 1 to its specified number, once each,
#' and no other name may appear. `partial = TRUE`, for a pilot only, reports
#' the counts and does not stop.
#' @param names,numbers The scenario or cell and the dataset or draw of each
#'   output.
#' @param expected Named integer vector of the specified numbers.
#' @noRd
guard_complete <- function(names, numbers, expected, partial = FALSE, label = "outputs") {
  bad <- character()
  for (nm in union(names(expected), unique(names))) {
    have <- sort(numbers[names == nm])
    want <- if (nm %in% names(expected)) seq_len(expected[[nm]]) else integer()
    if (!identical(as.integer(have), as.integer(want))) {
      bad <- c(bad, sprintf("%s: %d of %d", nm, length(have), length(want)))
    }
  }
  if (!length(bad)) return(invisible(TRUE))
  if (partial) {
    message(label, ": partial collation, ", length(bad), " cells incomplete")
    return(invisible(FALSE))
  }
  stop(label, ": ", length(bad), " cells are not complete:\n",
       paste(utils::head(bad, 20), collapse = "\n"), call. = FALSE)
}

#' Stop unless the rows of two tables pair one to one
#'
#' Every row of `a` and of `b` must match exactly one row of the other on
#' `keys`, and each column of `cols` must be NA in both rows of a pair or in
#' neither. Filter out rows that are not meant to pair before calling.
#' @noRd
guard_pairs <- function(a, b, keys, cols = character(), label = "comparison") {
  key <- function(d) do.call(paste, c(unname(as.list(d[keys])), sep = "\r"))
  ka <- key(a)
  kb <- key(b)
  i <- match(ka, kb)
  one_sided <- vapply(cols, function(cl) {
    sum(!is.na(i) & xor(is.na(a[[cl]]), is.na(b[[cl]][i])))
  }, numeric(1))
  n <- c("keys repeated in the first table" = sum(duplicated(ka)),
         "keys repeated in the second table" = sum(duplicated(kb)),
         "rows of the first table without a match" = sum(is.na(i)),
         "rows of the second table without a match" = sum(!kb %in% ka),
         stats::setNames(one_sided, paste("pairs with", cols, "NA on one side only")))
  if (any(n > 0)) {
    stop(label, ": ", paste(n[n > 0], names(n)[n > 0], collapse = "; "), call. = FALSE)
  }
  invisible(length(ka))
}

#' Stop when a table's rule verdicts differ from the current thresholds
#'
#' Recomputes every `pass_<rule>` column of an equation table from its
#' diagnostics with `passes_rule()` and the `div_max` of `rules`. A stored
#' verdict of NA differs from a recomputed TRUE or FALSE.
#' @noRd
guard_rules <- function(eq, rules = part3_rules(), label = "rule verdicts") {
  if (is.null(eq) || !nrow(eq)) return(invisible(0L))
  need <- c("div_ratio", "max_rhat", "min_ess")
  if (any(startsWith(names(eq), "pass_")) && !all(need %in% names(eq))) {
    stop(label, ": the table lacks ", paste(setdiff(need, names(eq)), collapse = ", "),
         ", so its verdicts cannot be checked", call. = FALSE)
  }
  bad <- character()
  for (r in rules$rule) {
    col <- paste0("pass_", r)
    if (!col %in% names(eq)) next
    want <- passes_rule(eq, rules$div_max[rules$rule == r])
    got <- eq[[col]]
    n <- sum(xor(is.na(got), is.na(want)) | (got != want) %in% TRUE)
    if (n) bad <- c(bad, sprintf("%s: %d rows", r, n))
  }
  guard_stop(bad, label)
  invisible(nrow(eq))
}

#' Guard pipeline and single-equation outputs
#'
#' @param outputs A list of outputs, each with `scenario` and `rep` and any of
#'   `spec`, `index`, `truth`, `seed`, `data_seed` and `data`.
#' @param defs The current definitions, one row per scenario, with `index`
#'   and the fields of `guard_fields` that apply.
#' @param simulate Function of a definition (as a list) and a dataset number
#'   that rebuilds the dataset, or `NULL`.
#' @param truth Function of a definition giving the true values, or `NULL`.
#' @param fields The fields of the stored `spec` compared with the definition.
#' @return The number of outputs checked, invisibly; stops on any difference.
#' @noRd
guard_outputs <- function(outputs, defs, simulate = NULL, truth = part2_truth_all,
                          label = "outputs", fields = guard_fields) {
  bad <- character()
  truths <- list()
  for (o in outputs) {
    row <- defs[defs$scenario == o$scenario, , drop = FALSE]
    if (nrow(row) != 1L) {
      bad <- c(bad, paste(o$scenario, "has no current definition"))
      next
    }
    def <- as.list(row)
    why <- character()
    if (!is.null(o$spec)) {
      for (k in intersect(intersect(names(o$spec), names(def)), fields)) {
        if (!guard_same(o$spec[[k]], def[[k]])) why <- c(why, k)
      }
    }
    if (!is.null(o$truth) && !is.null(truth)) {
      if (is.null(truths[[o$scenario]])) truths[[o$scenario]] <- truth(def)
      want <- truths[[o$scenario]]
      k <- intersect(names(o$truth), names(want))
      if (!guard_same(unname(o$truth[k]), unname(want[k]))) why <- c(why, "truth")
    }
    if (!is.null(o$index) && !guard_same(as.numeric(o$index), as.numeric(def$index))) {
      why <- c(why, "index")
    }
    if (!is.null(o$seed) && !guard_same_seed(o$seed, part2_seed(def, o$rep))) {
      why <- c(why, "seed")
    }
    if (!is.null(o$data_seed) &&
          !guard_same(as.numeric(o$data_seed), as.numeric(part3_data_seed(def, o$rep)))) {
      why <- c(why, "data seed")
    }
    if (!is.null(o$data) && !is.null(simulate)) {
      d <- if (is.data.frame(o$data)) o$data$response else o$data
      if (!identical(as.numeric(d), as.numeric(simulate(def, o$rep)$response))) {
        why <- c(why, "data")
      }
    }
    if (length(why)) {
      bad <- c(bad, sprintf("%s dataset %d: %s", o$scenario, o$rep,
                            paste(why, collapse = ", ")))
    }
  }
  guard_stop(bad, label)
  invisible(length(outputs))
}

#' Guard the averaging seeds of an `avg` table against the code
#'
#' Pseudo-BMA rows take `part3_avg_seeds()`, stacking rows `stacking_seeds()`
#' (where a `method` column says so). Rows with no seed reuse stored weights.
#' A refit row may carry the primary route's seed only as a copy of the
#' primary row, which is what a dataset with nothing refitted stores.
#' @noRd
guard_avg_seeds <- function(avg, defs, label = "averages") {
  if (is.null(avg) || !nrow(avg)) return(invisible(0L))
  off <- avg_seed_mismatch(avg, defs)
  guard_stop(sprintf("%s dataset %d %s %s: seed %s", avg$scenario[off], avg$rep[off],
                     avg$route[off], avg$rule[off], format(avg$seed[off], scientific = FALSE)),
             label)
  invisible(sum(!is.na(avg$seed)))
}

#' Rows of an `avg` table whose seed differs from the code's
#' @noRd
avg_seed_mismatch <- function(avg, defs) {
  rules <- part3_rules()
  idx <- defs$index[match(avg$scenario, defs$scenario)]
  route_i <- c(primary = 1L, refit = 2L)
  stk <- if ("method" %in% names(avg)) avg$method == "stacking" else rep(FALSE, nrow(avg))
  meth <- if ("method" %in% names(avg)) avg$method else ""
  key <- paste(avg$scenario, avg$rep, meth, avg$rule)
  primary_seed <- stats::setNames(avg$seed, key)[avg$route == "primary"]
  has <- which(!is.na(avg$seed))
  expect <- function(j, r) {
    fun <- if (stk[j]) stacking_seeds else part3_avg_seeds
    fun(list(index = idx[j]), avg$rep[j], r, rules)[[avg$rule[j]]]
  }
  ok <- vapply(has, function(j) {
    want <- expect(j, route_i[[avg$route[j]]])
    if (!is.na(want) && abs(avg$seed[j] - want) < 0.5) return(TRUE)
    copy <- avg$route[j] == "refit" && isTRUE(primary_seed[key[j]] == avg$seed[j])
    copy && abs(avg$seed[j] - expect(j, 1L)) < 0.5
  }, logical(1))
  has[!ok]
}


#' Whether an SBC draw's data equal the data rebuilt from its truth and seed
#'
#' Exact, except for `ecxll5`: the production commit writes its curve without
#' `pow()`, so data simulated from it at bd160b83 differ in the last digits
#' when rebuilt there (relative difference at most 1e-10 in Part 4's cells).
#' @noRd
guard_same_data <- function(data, rebuilt, equation) {
  a <- as.numeric(data)
  b <- as.numeric(rebuilt)
  if (identical(a, b)) return(TRUE)
  identical(equation, "ecxll5") && length(a) == length(b) &&
    isTRUE(all(abs(a - b) <= 1e-8 * pmax(1, abs(b))))
}

#' Guard SBC outputs
#'
#' Each draw's cell must be defined, its prior file must carry the cell's
#' `cell_index`, its true values must be row `i` of the prior file's draws,
#' its data must be rebuilt from those values and the data seed, and its prior
#' set must be the cell's: as recorded with the draw or the prior file, or,
#' where neither records it, by rebuilding the prior with `prior_of`.
#' @param draws A list of SBC outputs.
#' @param cells The current cells, with `cell`, `cell_index`, `equation` and
#'   `prior_type`.
#' @param priors A list of prior files (each with `cell`, `prior` and `draws`).
#' @param design_of Function of a cell row giving its design list.
#' @param prior_of Function of a cell row and its design giving the prior the
#'   cell fixes; `part5_sbc_prior()` builds it with `bayesnec::get_priors()`.
#' @noRd
guard_sbc <- function(draws, cells, priors, design_of,
                      prior_of = function(row, dd) part5_sbc_prior(row$equation, dd),
                      label = "SBC outputs") {
  bad <- character()
  pri <- stats::setNames(priors, vapply(priors, function(p) p$cell$cell, ""))
  dds <- list()
  prior_ok <- list()
  # Entries compared as text, so that the order of rows does not matter.
  same_prior <- function(a, b) {
    key <- function(x) {
      x <- as.data.frame(x)[, c("prior", "class", "nlpar", "lb", "ub")]
      x[is.na(x)] <- ""
      sort(do.call(paste, c(x, sep = "|")))
    }
    identical(key(a), key(b))
  }
  for (o in draws) {
    row <- cells[cells$cell == o$cell, , drop = FALSE]
    if (nrow(row) != 1L) {
      bad <- c(bad, paste(o$cell, "has no current definition"))
      next
    }
    why <- character()
    p <- pri[[o$cell]]
    if (is.null(p)) {
      why <- c(why, "no prior file")
    } else {
      if (!guard_same(as.numeric(p$cell$cell_index), as.numeric(row$cell_index))) {
        why <- c(why, "cell_index")
      }
      if (!guard_same(unname(unlist(p$draws[o$i, , drop = FALSE])), unname(o$theta))) {
        why <- c(why, "truth")
      }
      if (!is.null(p$prior_type) && !guard_same(p$prior_type, row$prior_type)) {
        why <- c(why, "prior set")
      }
    }
    if (!is.null(o$prior_type) && !guard_same(o$prior_type, row$prior_type)) {
      why <- c(why, "prior set")
    }
    if (is.null(dds[[o$cell]])) dds[[o$cell]] <- design_of(row)
    if (!is.null(p) && is.null(p$prior_type) && is.null(o$prior_type)) {
      if (is.null(prior_ok[[o$cell]])) {
        prior_ok[[o$cell]] <- same_prior(p$prior, prior_of(row, dds[[o$cell]]))
      }
      if (!prior_ok[[o$cell]]) why <- c(why, "prior")
    }
    theta <- as.list(o$theta)
    seed <- part4_sbc_seeds(row$cell_index, o$i)[["data"]]
    sim <- part5_sbc_data(row$equation, theta, dds[[o$cell]], seed)
    if (!guard_same_data(o$data, sim$response, row$equation)) why <- c(why, "data")
    if (length(why)) {
      bad <- c(bad, sprintf("%s draw %d: %s", o$cell, o$i, paste(unique(why),
                                                                  collapse = ", ")))
    }
  }
  guard_stop(bad, label)
  invisible(length(draws))
}

#' Guard second SBC runs
#'
#' Each run's cell must be defined and its three seeds must be the code's. Its
#' true values must be row `i` of the cell's prior file and its data must be
#' rebuilt from them and the data seed, as `guard_sbc()` checks a first run.
#' @param prior_file Function of a cell row giving the path of its prior file.
#' @param design_of Function of a cell row giving its design list.
#' @noRd
guard_sbc2 <- function(runs, cells, prior_file, design_of, label = "second runs") {
  bad <- character()
  pds <- list()
  dds <- list()
  for (o in runs) {
    row <- cells[cells$cell == o$cell, , drop = FALSE]
    if (nrow(row) != 1L) {
      bad <- c(bad, paste(o$cell, "has no current definition"))
      next
    }
    why <- character()
    want <- sbc2_seeds(row$cell_index, o$i)
    if (!guard_same_seed(o$seeds[names(want)], want)) why <- c(why, "seeds")
    if (is.null(pds[[o$cell]])) {
      f <- prior_file(row)
      pds[[o$cell]] <- if (file.exists(f)) readRDS(f) else FALSE
      dds[[o$cell]] <- design_of(row)
    }
    pd <- pds[[o$cell]]
    if (isFALSE(pd)) {
      why <- c(why, "no prior file")
    } else {
      theta <- as.list(pd$draws[o$i, , drop = FALSE])
      if (!guard_same(unname(unlist(theta)), unname(o$theta))) why <- c(why, "truth")
      sim <- part5_sbc_data(row$equation, theta, dds[[o$cell]], want[["data"]])
      if (!guard_same_data(o$data, sim$response, row$equation)) why <- c(why, "data")
    }
    if (length(why)) {
      bad <- c(bad, sprintf("%s draw %d: %s", o$cell, o$i, paste(why, collapse = ", ")))
    }
  }
  guard_stop(bad, label)
  invisible(length(runs))
}
