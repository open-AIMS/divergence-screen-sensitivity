# Collate the second SBC runs with the first runs' ranks.
#
#   Rscript analysis/sbc2_collate.R [<fetched directory> [<output file>]] [--partial]
#
# Reads the files fetched by `PART_DIR=sbc2 hpc/part3-hpc.sh fetch` (by default
# into ignore/sbc2/): sbc/out/<cell>/draw_NNN.rds. The first runs are read from
# the collated tables of their source (data/part4, data/part5, data/logaxis,
# data/dense); a source not yet collated is skipped with a message. Writes (by
# default) data/sbc2/sbc2_tables.rds, a list of
# - `cells`: the cells with second runs (`sbc2_cells()`);
# - `draws`: one row per second run, with its three seeds, whether its data
#   and true values are identical to the first run's, and its seconds;
# - `diag`, `ranks` and `nsec`: the second runs, as Part 5's `sbc_diag`,
#   `sbc_ranks` and `sbc_nsec` with route `second`;
# - `paired`: one row per draw, quantity and route (primary, refit, second),
#   with the rank, the run's own divergent share (`div_own`) and the shares of
#   the first run's default route (`div_first`) and of the second run
#   (`div_second`);
# - `meta`.
# The R15_r2_p70 cells take Part 4's ranks, and their NSEC ranks from Part 5,
# which ranked it for five equations at draws 1-200. Every table has a
# `prior_type` column. The thinned draws go to the git-ignored
# <fetched directory>/sbc2_thin.rds. Stops if a run's seeds differ from the
# code, if its true values or data differ from those rebuilt from the cell's
# prior file (read from ignore/<source>/sbc/priors/), if it was not made at the
# production bayesnec commit, or if a cell of a source with second runs lacks
# draws (R/guard.R). `--partial` (pilots only) reports incomplete cells
# instead of stopping. The `ecxll5` cells whose first runs were made at
# bd160b83 take both runs from the refits of plan section 11 (see `recfit`
# below); the script stops if data/recfit lacks any of their draws, unless
# `--partial`.
args <- commandArgs(trailingOnly = TRUE)
partial <- "--partial" %in% args
args <- args[args != "--partial"]
src <- if (length(args) >= 1) args[1] else "ignore/sbc2"
dest <- if (length(args) >= 2) args[2] else "data/sbc2/sbc2_tables.rds"
for (f in c("R/simulate.R", "R/rules.R", "R/part3_sim.R", "R/part4_sim.R",
            "R/part4_sbc.R", "R/part5_sbc.R", "R/logaxis.R", "R/dense.R", "R/priorset.R",
            "R/sbc2.R", "R/guard.R", "R/recfit.R")) {
  source(f)
}
design <- part2_read_design()
files <- list.files(file.path(src, "sbc", "out"), "^draw_[0-9]+\\.rds$", recursive = TRUE,
                    full.names = TRUE)
runs <- lapply(files, readRDS)
all_cells <- sbc2_cells(design)
cells <- all_cells
guard_sbc2(runs, cells,
           prior_file = function(row) {
             file.path("ignore", row$source, "sbc", "priors", paste0(row$cell, ".rds"))
           },
           design_of = function(row) sbc2_design(design, row))
guard_commit(runs, guard_allowed_commits(), "second runs")
run_cells <- vapply(runs, `[[`, "", "cell")
todo <- cells[cells$in_sbc2 & cells$source %in% cells$source[cells$cell %in% run_cells], ]
guard_complete(run_cells, vapply(runs, `[[`, 1, "i"),
               stats::setNames(todo$n_draws, todo$cell), partial, "second runs")
cells <- cells[cells$cell %in% vapply(runs, `[[`, "", "cell"), ]
tag <- function(o, d) {
  if (is.null(d) || !NROW(d)) return(NULL)
  cbind(cell = o$cell, equation = o$equation, design = o$design, i = o$i,
        as.data.frame(d), stringsAsFactors = FALSE)
}
draws <- dplyr::bind_rows(lapply(runs, function(o) {
  data.frame(cell = o$cell, equation = o$equation, design = o$design, source = o$source,
             i = o$i, seed_data = o$seeds[["data"]], seed_first = o$seeds[["fit"]],
             seed_second = o$seeds[["second"]], data_match = o$data_match,
             theta_match = o$theta_match, fit_error = !is.null(o$error),
             seconds = o$seconds, stringsAsFactors = FALSE)
}))
diag <- dplyr::bind_rows(lapply(runs, function(o) tag(o, o$diag)))
ranks <- dplyr::bind_rows(lapply(runs, function(o) tag(o, o$ranks)))
nsec <- dplyr::bind_rows(lapply(runs, function(o) {
  if (is.null(o$nsec_ref)) return(NULL)
  tag(o, data.frame(route = names(o$nsec_ref), nsec_ref = unname(o$nsec_ref),
                    o$nsec_check, row.names = NULL))
}))
thin <- dplyr::bind_rows(lapply(runs, function(o) {
  if (is.null(o$thin)) return(NULL)
  tag(o, cbind(route = "second", j = seq_len(nrow(o$thin$second)), o$thin$second))
}))

# First runs, from the tables of each source.
tables <- c(part4 = "data/part4/part4_tables.rds", part5 = "data/part5/part5_tables.rds",
            logaxis = "data/logaxis/logaxis_tables.rds", dense = "data/dense/dense_tables.rds",
            priorset = "data/priorset/priorset_tables.rds")
first <- lapply(unique(cells$source), function(s) {
  if (!file.exists(tables[[s]])) {
    message("no collated table for ", s, "; its first runs are left out")
    return(NULL)
  }
  t <- read_collated(tables[[s]], design)
  keep <- cells$cell[cells$source == s & cells$in_sbc2]
  r <- t$sbc_ranks[t$sbc_ranks$cell %in% keep, ]
  d <- t$sbc_diag[t$sbc_diag$cell %in% keep, ]
  if (identical(s, "part4")) {
    # Part 5 ranked the NSEC of these cells; its other ranks repeat Part 4's.
    p5 <- read_collated(tables[["part5"]], design)$sbc_ranks
    r <- rbind(r, p5[p5$cell %in% keep & p5$quantity == "nsec", names(r)])
  }
  list(ranks = r[, c("cell", "i", "route", "quantity", "rank", "L")],
       diag = d[, c("cell", "i", "route", "div_ratio")])
})
# The `ecxll5` cells whose stored first runs were made at bd160b83 take both
# runs from the refits of plan section 11. Once collated, those are expected in
# data/recfit/recfit_tables.rds as `sbc_ranks` and `sbc_diag` (first runs) and
# `sbc2_ranks` and `sbc2_diag` (second runs), in the formats of these tables.
recfit_cells <- recfit_sbc_cells(design)$cell
recfit_path <- "data/recfit/recfit_tables.rds"
if (file.exists(recfit_path)) {
  rf <- read_collated(recfit_path, design)
  # Count draws, not ranks: a draw whose fit failed has no ranks or diagnostics.
  want <- stats::setNames(recfit_sbc_cells(design)$n_draws, recfit_cells)
  for (run in c("sbc_draws", "sbc2_draws")) {
    d <- rf[[run]][rf[[run]]$cell %in% recfit_cells, ]
    guard_complete(d$cell, d$i, want, partial, paste(run, "of the refits in data/recfit"))
  }
  first <- c(first, list(list(
    ranks = rf$sbc_ranks[rf$sbc_ranks$cell %in% recfit_cells,
                         c("cell", "i", "route", "quantity", "rank", "L")],
    diag = rf$sbc_diag[rf$sbc_diag$cell %in% recfit_cells,
                       c("cell", "i", "route", "div_ratio")]
  )))
  ranks <- dplyr::bind_rows(ranks, rf$sbc2_ranks[rf$sbc2_ranks$cell %in% recfit_cells, ])
  diag <- dplyr::bind_rows(diag, rf$sbc2_diag[rf$sbc2_diag$cell %in% recfit_cells, ])
  cells <- all_cells[all_cells$cell %in% c(cells$cell, unique(rf$sbc2_diag$cell)), ]
} else if (partial) {
  message(recfit_path, " is not collated yet; left out: ", paste(recfit_cells, collapse = ", "))
} else {
  stop(recfit_path, " is not collated yet; the cells ", paste(recfit_cells, collapse = ", "),
       " are read from it", call. = FALSE)
}
first_ranks <- dplyr::bind_rows(lapply(first, `[[`, "ranks"))
first_diag <- dplyr::bind_rows(lapply(first, `[[`, "diag"))
second_div <- dplyr::select(diag, cell, i, div_second = div_ratio)
first_div <- first_diag |>
  dplyr::filter(route == "primary") |>
  dplyr::select(cell, i, div_first = div_ratio)
paired <- dplyr::bind_rows(
  first_ranks |>
    dplyr::inner_join(dplyr::rename(first_diag, div_own = div_ratio),
                      by = c("cell", "i", "route")),
  ranks |>
    dplyr::select(cell, i, route, quantity, rank, L) |>
    dplyr::inner_join(dplyr::select(diag, cell, i, route, div_own = div_ratio),
                      by = c("cell", "i", "route"))
) |>
  dplyr::inner_join(second_div, by = c("cell", "i")) |>
  dplyr::inner_join(first_div, by = c("cell", "i")) |>
  dplyr::left_join(dplyr::select(all_cells, cell, equation, design, source), by = "cell") |>
  dplyr::relocate(cell, equation, design, source, i, route, quantity)

sessions <- lapply(runs, `[[`, "session")
meta <- list(
  n_runs = length(runs), seed_offset = sbc2_seed_offset, L = part4_sbc_L,
  bayesnec_sha = unique(vapply(sessions, function(s) {
    if (is.null(s$bayesnec_sha)) NA_character_ else s$bayesnec_sha
  }, "")),
  provenance = unique(unlist(lapply(sessions, function(s) {
    grep("^compendium_commit", s$provenance, value = TRUE)
  }))),
  hosts = table(vapply(sessions, function(s) s$host, "")),
  first_tables = tables[unique(cells$source)]
)
dir.create(dirname(dest), recursive = TRUE, showWarnings = FALSE)
saveRDS(add_prior_type(list(cells = cells, draws = draws, diag = diag, ranks = ranks,
                            nsec = nsec, paired = paired, meta = meta), design),
        dest)
saveRDS(thin, file.path(src, "sbc2_thin.rds"))
cat("second runs:", nrow(draws), " fit errors:", sum(draws$fit_error),
    " data identical:", sum(draws$data_match, na.rm = TRUE), "of",
    sum(!is.na(draws$data_match)), " true values identical:",
    sum(draws$theta_match, na.rm = TRUE), "\n")
print(table(draws$cell))
if (nrow(nsec)) {
  cat("NSEC check: fits", nrow(nsec), " with any mismatch", sum(nsec$mismatch > 0),
      " largest difference", signif(max(nsec$max_diff), 3), "\n")
}
