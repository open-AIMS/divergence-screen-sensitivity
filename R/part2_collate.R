# Collate the per-replicate summaries of Part 2 into tables.

#' Read every summary of one arm
#'
#' @param dir The arm's `summary` directory, e.g. `ignore/part2/armA/summary`.
#' @param route `"primary"` or `"refit"` (file suffix).
#' @return A list of data frames: `eq`, `est`, `necbeta`, `timing`, `truth`,
#'   each with `scenario` and `rep` columns.
#' @noRd
part2_collate <- function(dir, route = "primary") {
  files <- list.files(dir, pattern = paste0("^rep_[0-9]+_", route, "\\.rds$"),
                      recursive = TRUE, full.names = TRUE)
  parts <- lapply(files, readRDS)
  tag <- function(s, x) {
    if (is.null(x) || !nrow(x)) return(NULL)
    cbind(scenario = s$scenario, rep = s$rep, x, stringsAsFactors = FALSE)
  }
  pick <- function(name) {
    do.call(rbind, lapply(parts, function(s) tag(s, s[[name]])))
  }
  truth <- do.call(rbind, lapply(parts, function(s) {
    data.frame(scenario = s$scenario, rep = s$rep, estimate = names(s$truth),
               truth = unname(s$truth), stringsAsFactors = FALSE)
  }))
  list(eq = pick("eq"), est = pick("est"), necbeta = pick("necbeta"),
       timing = pick("timing"), truth = truth)
}
