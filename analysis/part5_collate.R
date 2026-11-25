# Collate the Part 5 outputs into the tables the report reads.
#
#   Rscript analysis/part5_collate.R [<fetched directory> [<output file>]] [--partial]
#
# Reads the files fetched by `PART_DIR=part5 hpc/part3-hpc.sh fetch` (by default
# into ignore/part5/): sbc/priors/<cell>.rds and sbc/out/<cell>/draw_NNN.rds.
# Writes data/part5/part5_tables.rds, a list of `sbc_cells`, `sbc_draws`,
# `sbc_diag` and `sbc_ranks` in Part 4's format (so that R/part4_score.R
# applies), with `sbc_nsec` (one row per draw and route: the NSEC reference and
# the check of the NSEC draws against nsec()), `sbc_post` (one row per draw
# and route: Spearman correlations within the thinned posterior), `repro` (the
# NSEC cells' ranks beside Part 4's for the same draws) and `meta`.
# The thinned draws themselves, about 10 KB per fit, go to the git-ignored
# <fetched directory>/part5_thin.rds. Stops if an output differs from the
# current definitions or was fitted at another bayesnec commit, or if a cell
# lacks draws (R/guard.R); rebuilding the SBC priors needs bayesnec.
# `--partial` (pilots only) reports incomplete cells instead of stopping.
args <- commandArgs(trailingOnly = TRUE)
partial <- "--partial" %in% args
args <- args[args != "--partial"]
src <- if (length(args)) args[1] else "ignore/part5"
dest <- if (length(args) >= 2) args[2] else "data/part5/part5_tables.rds"
for (f in c("R/simulate.R", "R/rules.R", "R/part2_average.R", "R/part3_sim.R",
            "R/part2_fit.R", "R/part4_sim.R", "R/part4_sbc.R",
            "R/part4_score.R", "R/part5_sbc.R", "R/guard.R")) {
  source(f)
}
design <- part2_read_design("data/part2/design.rds")
read_all <- function(dir, pattern) {
  files <- list.files(dir, pattern = pattern, recursive = TRUE, full.names = TRUE)
  lapply(files, readRDS)
}
cells <- part5_cells()
dds <- lapply(stats::setNames(seq_len(nrow(cells)), cells$cell),
              function(k) part5_sbc_design(design, cells[k, ]))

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
})) |>
  dplyr::left_join(cells[, c("cell", "family", "scale", "trials", "cell_index")],
                   by = "cell")

draws <- read_all(file.path(src, "sbc", "out"), "^draw_[0-9]+\\.rds$")
cells$prior_type <- vapply(seq_len(nrow(cells)), function(k) {
  if (cells$family[k] == "binomial") return("uninformative")
  part4_sbc_design(design, cells$design[k])$prior_type
}, "")
guard_sbc(draws, cells, pri, function(row) part5_sbc_design(design, row),
          label = "Part 5 SBC outputs")
guard_commit(draws, guard_allowed_commits(stored = TRUE), "Part 5 SBC outputs")
# Part 5 ran draws 1-200 of the NSEC cells and 1-300 of the binomial cells.
guard_complete(vapply(draws, `[[`, "", "cell"), vapply(draws, `[[`, 1, "i"),
               stats::setNames(ifelse(cells$family == "binomial", 300L, 200L), cells$cell),
               partial, "Part 5 SBC draws")
# The step share reads a binomial count as a proportion of its trials.
step_of <- function(o) {
  dd <- dds[[o$cell]]
  y <- if (identical(o$family, "binomial")) o$data / o$trials else o$data
  part4_step_share(y, dd$conc)
}
sbc_draws <- dplyr::bind_rows(lapply(draws, function(o) {
  th <- as.list(o$theta)
  names(th) <- sub("^b_(.*)_Intercept$", "\\1", names(th))
  cbind(data.frame(cell = o$cell, equation = o$equation, design = o$design,
                   family = o$family, scale = o$scale, trials = o$trials,
                   i = o$i, flat = o$flags[["flat"]], rising = o$flags[["rising"]],
                   fit_error = !is.null(o$error),
                   refit_error = !is.null(o$refit_error), seconds = o$seconds,
                   step_share = step_of(o), stringsAsFactors = FALSE),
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
# Spearman correlations within each thinned posterior, over finite draws.
rho <- function(a, b) {
  k <- is.finite(a) & is.finite(b)
  if (sum(k) < 10 || stats::sd(a[k]) == 0 || stats::sd(b[k]) == 0) return(NA_real_)
  stats::cor(a[k], b[k], method = "spearman")
}
sbc_post <- dplyr::bind_rows(lapply(draws, function(o) {
  if (is.null(o$thin)) return(NULL)
  dplyr::bind_rows(lapply(names(o$thin), function(r) {
    t <- o$thin[[r]]
    tag(o, data.frame(route = r, n = nrow(t),
                      rho_beta_ec10 = rho(t$beta, t$ec10),
                      rho_beta_ec50r = rho(t$beta, t$ec50r),
                      rho_beta_nsec = rho(t$beta, t$nsec)))
  }))
}))
thin <- dplyr::bind_rows(lapply(draws, function(o) {
  if (is.null(o$thin)) return(NULL)
  dplyr::bind_rows(lapply(names(o$thin), function(r) {
    tag(o, cbind(route = r, j = seq_len(nrow(o$thin[[r]])), o$thin[[r]]))
  }))
}))

# The NSEC cells repeat Part 4's fits: compare their ranks for the same draws.
p4 <- readRDS("data/part4/part4_tables.rds")$sbc_ranks
repro <- sbc_ranks |>
  dplyr::filter(cell %in% p4$cell) |>
  dplyr::select(cell, i, route, quantity, rank, truth) |>
  dplyr::inner_join(p4 |> dplyr::select(cell, i, route, quantity, rank_p4 = rank,
                                        truth_p4 = truth),
                    by = c("cell", "i", "route", "quantity")) |>
  dplyr::mutate(same_rank = rank == rank_p4,
                same_truth = truth == truth_p4 | (is.na(truth) & is.na(truth_p4)))

sessions <- lapply(draws, `[[`, "session")
meta <- list(
  n_sbc = length(draws), offset = part5_binfull_offset,
  bayesnec_sha = unique(vapply(sessions, function(s) {
    if (is.null(s$bayesnec_sha)) NA_character_ else s$bayesnec_sha
  }, "")),
  provenance = unique(unlist(lapply(sessions, function(s) {
    grep("^compendium_commit", s$provenance, value = TRUE)
  }))),
  hosts = table(vapply(sessions, `[[`, "", "host")),
  L = part4_sbc_L
)
dir.create("data/part5", showWarnings = FALSE)
saveRDS(list(sbc_cells = sbc_cells, sbc_draws = sbc_draws, sbc_diag = sbc_diag,
             sbc_ranks = sbc_ranks, sbc_nsec = sbc_nsec, sbc_post = sbc_post,
             repro = repro, meta = meta),
        dest)
saveRDS(thin, file.path(src, "part5_thin.rds"))
cat("SBC draws:", nrow(sbc_draws), " fit errors:", sum(sbc_draws$fit_error), "\n")
print(table(sbc_draws$cell))
if (nrow(sbc_nsec)) {
  cat("NSEC check: fits", nrow(sbc_nsec), " with any mismatch",
      sum(sbc_nsec$mismatch > 0), " largest difference",
      signif(max(sbc_nsec$max_diff), 3), "\n")
}
if (nrow(repro)) {
  cat("Ranks equal to Part 4:", sum(repro$same_rank), "of", nrow(repro), "\n")
}
