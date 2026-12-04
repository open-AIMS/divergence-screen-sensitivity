# Seed audit across every analysis (plan section 11, item 5).
#
#   Rscript analysis/seed_audit.R [<tables file> ...]
#
# Builds every pipeline scenario and SBC cell from the code, with its index
# and every seed it uses, and checks that
# 1. no two pipeline scenarios share an index, and no two SBC cells share a
#    cell_index;
# 2. no seed value serves two datasets, draws or purposes, apart from the
#    sharing the design intends: a stored dataset's data and fit seeds are
#    equal, Part 5 repeats Part 4's NSEC cells, a prior-set variant fits its
#    stored cell's datasets, a families cell under the regularising set or
#    of the `all` set fits those of the cell its `data_index` names, and an
#    `all` cell or a betaprior scenario is fitted with the seeds of its
#    comparator (`fit_index`);
# 3. no record refit (plan section 11) shares an index with a pipeline
#    scenario;
# 4. the indices and seeds recorded in every collated table in data/, and in
#    any tables file named on the command line, equal those the code gives.
# Pipeline indices and SBC cell indices are separate spaces: the same number
# in both gives different seeds. Stops with an error if a check fails.
args <- commandArgs(trailingOnly = TRUE)
for (f in c("R/simulate.R", "R/rules.R", "R/part1_record.R", "R/part2_average.R",
            "R/part3_sim.R", "R/part3_run.R", "R/part2_run.R", "R/part4_sim.R",
            "R/part4_sbc.R", "R/part5_sbc.R", "R/logaxis.R", "R/dense.R",
            "R/priorset.R", "R/sbc2.R", "R/stacking.R", "R/guard.R", "R/families.R",
            "R/betaprior.R", "R/records.R")) {
  source(f)
}
design <- part2_read_design()
rules <- part3_rules()
failures <- character()
fail <- function(msg) failures <<- c(failures, msg)

# Pipeline scenarios: index, the index that fixes the datasets, datasets fitted
# and whether they are averaged.
p2 <- part2_scenarios(design)
pa <- priorset_scenarios(design)
psa <- priorset_a_scenarios(design)
fm <- families_scenarios(design)
bp <- betaprior_scenarios(design)
pipe <- rbind(
  data.frame(analysis = "part2", scenario = p2$scenario, index = p2$index,
             data_index = p2$index, n = 100L, averaged = p2$arm == "B"),
  data.frame(analysis = "part3", part3_scenarios(design)[, c("scenario", "index")],
             data_index = part3_scenarios(design)$index, n = 50L, averaged = TRUE),
  data.frame(analysis = "part4", part4_scenarios(design)[, c("scenario", "index")],
             data_index = part4_scenarios(design)$index, n = 50L, averaged = TRUE),
  data.frame(analysis = "logaxis", logaxis_scenarios(design)[, c("scenario", "index")],
             data_index = logaxis_scenarios(design)$index, n = 50L, averaged = TRUE),
  data.frame(analysis = "dense", dense_scenarios(design)[, c("scenario", "index")],
             data_index = dense_scenarios(design)$index, n = 50L, averaged = TRUE),
  data.frame(analysis = "dense", fine_scenarios(design)[, c("scenario", "index")],
             data_index = fine_scenarios(design)$index, n = 50L, averaged = TRUE),
  data.frame(analysis = "dense", dense_a_scenarios(design)[, c("scenario", "index")],
             data_index = dense_a_scenarios(design)$index, n = 100L, averaged = FALSE),
  data.frame(analysis = "dense", d1r3_scenarios(design)[, c("scenario", "index")],
             data_index = d1r3_scenarios(design)$data_index, n = 100L, averaged = FALSE),
  data.frame(analysis = "priorset", scenario = pa$scenario, index = pa$index,
             data_index = pa$data_index, n = pa$n_datasets, averaged = TRUE),
  data.frame(analysis = "priorset", scenario = psa$scenario, index = psa$index,
             data_index = psa$data_index, n = psa$n_datasets, averaged = FALSE),
  data.frame(analysis = "families", scenario = fm$scenario, index = fm$index,
             data_index = fm$data_index, n = fm$n_datasets, averaged = TRUE),
  data.frame(analysis = "betaprior", scenario = bp$scenario, index = bp$index,
             data_index = bp$data_index, n = bp$n_datasets, averaged = TRUE)
)
# The index whose fit seeds a scenario uses: its own, except an `all` cell's
# and a betaprior scenario's.
pipe$fit_index <- pipe$index
k <- match(fm$scenario, pipe$scenario)
pipe$fit_index[k] <- fm$fit_index
k <- match(bp$scenario, pipe$scenario)
pipe$fit_index[k] <- bp$fit_index

# SBC cells. Part 5's Gaussian cells are Part 4's, rerun under the same names.
p5 <- part5_cells()
sbc <- rbind(
  data.frame(analysis = "part4", part4_sbc_cells()[, c("cell", "cell_index")], n = 500L),
  data.frame(analysis = "part5", p5[p5$family == "binomial", c("cell", "cell_index")],
             n = 300L),
  data.frame(analysis = "logaxis", logaxis_sbc_cells()[, c("cell", "cell_index")],
             n = 500L),
  data.frame(analysis = "dense", dense_sbc_cells()[, c("cell", "cell_index")], n = 500L),
  data.frame(analysis = "priorset", priorset_sbc_cells(design)[, c("cell", "cell_index")],
             n = 500L),
  data.frame(analysis = "families", families_sbc_cells()[, c("cell", "cell_index")],
             n = families_n_draws),
  data.frame(analysis = "betaprior", betaprior_sbc_cells()[, c("cell", "cell_index")],
             n = betaprior_n_draws)
)
stopifnot(all(p5$cell[p5$family == "gaussian"] %in% sbc$cell))
# Record refits: one fit per record and prior set, with no data seeds.
rec <- records_scenarios()
rec$scenario <- paste(rec$anon_id, rec$prior_type)

cat("1. Indices\n")
cat("pipeline scenarios:", nrow(pipe), " indices", paste(range(pipe$index), collapse = "-"),
    "\nSBC cells:", nrow(sbc), " cell indices", paste(range(sbc$cell_index), collapse = "-"),
    "\n")
if (anyDuplicated(pipe$scenario)) fail("a pipeline scenario is defined twice")
if (anyDuplicated(pipe$index)) {
  fail(paste("pipeline indices shared:",
             paste(unique(pipe$index[duplicated(pipe$index)]), collapse = ", ")))
}
if (anyDuplicated(sbc$cell_index)) {
  fail(paste("SBC cell indices shared:",
             paste(unique(sbc$cell_index[duplicated(sbc$cell_index)]), collapse = ", ")))
}
cat("record refits:", nrow(rec), " indices", paste(range(rec$index), collapse = "-"), "\n")
if (anyDuplicated(rec$index) || length(intersect(rec$index, pipe$index))) {
  fail("a record refit shares an index with another refit or a pipeline scenario")
}
if (!all(pipe$data_index %in% pipe$index[pipe$index == pipe$data_index])) {
  fail("a variant's data_index is not the index of a stored scenario")
}
# Fit seeds are shared only by an `all` cell or a betaprior scenario and its
# comparator, on the same data.
shares <- pipe$fit_index != pipe$index
fo <- match(pipe$fit_index, pipe$index)
sharer <- rbind(fm[fm$model_set == "all", c("scenario", "comparator")],
                bp[, c("scenario", "comparator")])
allowed <- pipe$scenario %in% sharer$scenario &
  pipe$scenario[fo] == sharer$comparator[match(pipe$scenario, sharer$scenario)] &
  pipe$data_index[fo] == pipe$data_index
if (anyNA(fo) || any(shares & !allowed %in% TRUE)) {
  fail("a scenario takes fit seeds other than its own or its comparator's on its data")
}
cat("scenarios fitted with another scenario's seeds:", sum(shares),
    "(the all cells and the betaprior scenarios, each with its comparator's)\n")
runs <- function(v) {
  v <- sort(unique(v))
  if (!length(v)) return("none")
  br <- c(0, which(diff(v) != 1), length(v))
  paste(vapply(seq_len(length(br) - 1), function(j) {
    lo <- v[br[j] + 1]
    hi <- v[br[j + 1]]
    if (lo == hi) lo else paste0(lo, "-", hi)
  }, ""), collapse = ", ")
}
cat("numbers used as both a pipeline index and an SBC cell index:",
    runs(intersect(pipe$index, sbc$cell_index)),
    "(separate spaces; their seeds differ, checked below)\n")

cat("\n2. Realised seeds\n")
owner <- pipe$scenario[match(pipe$data_index, pipe$index)]
rows <- list()
for (k in seq_len(nrow(pipe))) {
  s <- pipe[k, ]
  rep0 <- 0:s$n
  rows[[length(rows) + 1L]] <- data.frame(
    seed = s$data_index * 1000 + rep0, use = "data",
    key = paste("dataset", owner[k], rep0))
  rep1 <- seq_len(s$n)
  # A stored dataset's fit seed is its data seed; a variant's is its own. An
  # `all` cell's are its comparator's, under the comparator's key.
  f <- pipe[match(s$fit_index, pipe$index), ]
  fit_key <- if (f$index == f$data_index) {
    paste("dataset", pipe$scenario[match(f$data_index, pipe$index)], rep1)
  } else {
    paste("fit", f$scenario, rep1)
  }
  rows[[length(rows) + 1L]] <- data.frame(seed = s$fit_index * 1000 + rep1, use = "fit",
                                          key = fit_key)
  if (s$averaged) {
    g <- expand.grid(rep = rep1, route = 1:2)
    v <- unlist(lapply(seq_len(nrow(g)), function(j) {
      part3_avg_seeds(list(index = s$index), g$rep[j], g$route[j], rules)
    }))
    rows[[length(rows) + 1L]] <- data.frame(
      seed = v, use = "average",
      key = paste("average", s$scenario, rep(g$rep, each = nrow(rules)),
                  rep(g$route, each = nrow(rules)), rules$rule))
  }
}
for (s in stacking_scenarios()$scenario) {
  idx <- pipe$index[pipe$scenario == s]
  g <- expand.grid(rep = 1:50, route = 1:2)
  v <- unlist(lapply(seq_len(nrow(g)), function(j) {
    stacking_seeds(list(index = idx), g$rep[j], g$route[j], rules)
  }))
  rows[[length(rows) + 1L]] <- data.frame(
    seed = v, use = "stacking",
    key = paste("stacking", s, rep(g$rep, each = nrow(rules)),
                rep(g$route, each = nrow(rules)), rules$rule))
}
for (k in seq_len(nrow(rec))) {
  r <- rec[k, ]
  v <- unlist(lapply(1:2, function(route) {
    records_avg_seeds(r$anon_id, r$prior_type, route, rules)
  }))
  rows[[length(rows) + 1L]] <- rbind(
    data.frame(seed = r$seed, use = "record fit", key = paste("record fit", r$scenario)),
    data.frame(seed = v, use = "record average",
               key = paste("record average", r$scenario, rep(1:2, each = nrow(rules)),
                           rules$rule))
  )
}
for (id in sprintf("R%02d", 1:51)) {
  for (route in 1:2) {
    rows[[length(rows) + 1L]] <- data.frame(
      seed = c(part1_seeds(id, route, nrow(rules)), part1_seeds(id, route, 10, 5e5)),
      use = "part1", key = paste("part1", id, route, c(seq_len(nrow(rules)),
                                                       paste0("noise", 1:10))))
  }
}
for (k in seq_len(nrow(sbc))) {
  i <- seq_len(sbc$n[k])
  ci <- sbc$cell_index[k]
  rows[[length(rows) + 1L]] <- rbind(
    data.frame(seed = 7e8 + 1e4 * ci + i, use = "sbc data", key = paste("sbc", sbc$cell[k], i)),
    data.frame(seed = 8e8 + 1e4 * ci + i, use = "sbc fit",
               key = paste("sbc fit", sbc$cell[k], i)),
    data.frame(seed = 9e8 + ci, use = "sbc prior", key = paste("sbc prior", sbc$cell[k])),
    data.frame(seed = 8e8 + 1e4 * ci + i + sbc2_seed_offset, use = "sbc2",
               key = paste("sbc2", sbc$cell[k], i))
  )
}
seeds <- unique(do.call(rbind, rows))
keys_per_seed <- tapply(seeds$key, seeds$seed, function(k) length(unique(k)))
shared <- as.numeric(names(keys_per_seed)[keys_per_seed > 1])
print(table(seeds$use))
cat("distinct seed values:", length(keys_per_seed), " values serving two purposes:",
    length(shared), "\n")
if (length(shared)) {
  ex <- seeds[seeds$seed %in% utils::head(shared, 5), ]
  print(ex[order(ex$seed), ], row.names = FALSE)
  fail(paste(length(shared), "seed values serve two datasets, draws or purposes"))
}
if (max(seeds$seed) > .Machine$integer.max) fail("a seed exceeds the largest integer")

cat("\n3. Collated tables\n")
files <- c(list.files("data", "_tables\\.rds$", recursive = TRUE, full.names = TRUE), args)
check <- function(what, got, want) {
  bad <- !is.na(got) & (is.na(want) | abs(got - want) > 0.5)
  if (any(bad)) fail(paste0(what, ": ", sum(bad), " of ", length(got), " differ from the code"))
  sum(!is.na(got))
}
for (f in files) {
  tabs <- readRDS(f)
  n <- 0
  for (nm in names(tabs)) {
    t <- tabs[[nm]]
    if (!is.data.frame(t) || !nrow(t)) next
    where <- paste(f, nm)
    if (all(c("scenario", "index") %in% names(t))) {
      n <- n + check(paste(where, "index"), t$index,
                     pipe$index[match(t$scenario, pipe$scenario)])
    }
    if (all(c("cell", "cell_index") %in% names(t))) {
      n <- n + check(paste(where, "cell_index"), t$cell_index,
                     sbc$cell_index[match(t$cell, sbc$cell)])
    }
    idx <- if ("scenario" %in% names(t)) pipe$index[match(t$scenario, pipe$scenario)]
    if (all(c("scenario", "rep", "route", "rule", "seed") %in% names(t))) {
      # A refit row may copy the primary row where nothing was refitted.
      off <- avg_seed_mismatch(t, pipe)
      if (length(off)) {
        fail(paste0(where, " seed: ", length(off), " of ", sum(!is.na(t$seed)),
                    " differ from the code"))
      }
      n <- n + sum(!is.na(t$seed))
    } else if (all(c("scenario", "rep", "seed") %in% names(t))) {
      fidx <- pipe$fit_index[match(t$scenario, pipe$scenario)]
      n <- n + check(paste(where, "seed"), t$seed, fidx * 1000 + t$rep)
    }
    if (all(c("scenario", "rep", "data_seed") %in% names(t))) {
      di <- pipe$data_index[match(t$scenario, pipe$scenario)]
      n <- n + check(paste(where, "data_seed"), t$data_seed, di * 1000 + t$rep)
    }
    if (all(c("anon_id", "prior_type", "route", "rule", "seed") %in% names(t))) {
      a <- t
      a$scenario <- paste(a$anon_id, a$prior_type)
      a$rep <- 1L
      off <- avg_seed_mismatch(a, rec)
      if (length(off)) {
        fail(paste0(where, " seed: ", length(off), " of ", sum(!is.na(t$seed)),
                    " differ from the code"))
      }
      n <- n + sum(!is.na(t$seed))
    } else if (all(c("anon_id", "prior_type", "seed") %in% names(t))) {
      n <- n + check(paste(where, "seed"), t$seed,
                     rec$seed[match(paste(t$anon_id, t$prior_type), rec$scenario)])
    }
    ci <- if ("cell" %in% names(t)) sbc$cell_index[match(t$cell, sbc$cell)]
    if (all(c("cell", "i", "seed_data") %in% names(t))) {
      n <- n + check(paste(where, "seed_data"), t$seed_data, 7e8 + 1e4 * ci + t$i)
    }
    if (all(c("cell", "i", "seed_fit") %in% names(t))) {
      n <- n + check(paste(where, "seed_fit"), t$seed_fit, 8e8 + 1e4 * ci + t$i)
    }
    if (all(c("cell", "seed_prior") %in% names(t))) {
      n <- n + check(paste(where, "seed_prior"), t$seed_prior, 9e8 + ci)
    }
    if (all(c("cell", "i", "seed_first") %in% names(t))) {
      n <- n + check(paste(where, "seed_first"), t$seed_first, 8e8 + 1e4 * ci + t$i)
    }
    if (all(c("cell", "i", "seed_second") %in% names(t))) {
      n <- n + check(paste(where, "seed_second"), t$seed_second,
                     8e8 + 1e4 * ci + t$i + sbc2_seed_offset)
    }
  }
  cat(sprintf("%-50s %8d recorded seeds or indices checked\n", f, n))
}

if (length(failures)) {
  cat("\nFAILED\n", paste0("- ", failures, collapse = "\n"), "\n", sep = "")
  quit(status = 1)
}
cat("\nAll checks passed.\n")
