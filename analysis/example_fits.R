# Curves and draws of example fits, for notes/results-to-date.md.
#
#   R_LIBS=~/R/lib-divsens-d7dc65e8 Rscript analysis/example_fits.R
#
# Reads the fits of the datasets chosen below from EXAMPLE_FITS (default
# ignore/examples/fits/, a copy of <scratch>/divsens/priorset/fits/) and writes
# data/examples/example_fits.rds. Put loo 2.10.1 and posterior 1.7.0 on the
# library path, as on the HPC: loo 2.8.0 draws different bootstrap weights for
# a rule that drops equations, and the check below then stops.
suppressPackageStartupMessages({
  library(dplyr)
  library(bayesnec)
})
stopifnot(utils::packageVersion("loo") == "2.10.1",
          utils::packageVersion("posterior") == "1.7.0")
for (f in c("R/rules.R", "R/average.R", "R/simulate.R", "R/part2_average.R")) {
  source(f)
}
cores <- 8
fit_root <- Sys.getenv("EXAMPLE_FITS", "ignore/examples/fits")
tabs <- readRDS("data/priorset/priorset_tables.rds")
rules <- c("none", "p0125", "p20000")
lower_asymptote <- c("nec4param", "ecx4param", "ecxll4", "ecxll5", "ecxwb1",
                     "ecxwb2")

# The dataset nearest its cell's medians: the smallest largest distance of
# its percentile ranks from 0.5, over every error and rule given.
typical_rep <- function(err) {
  err |>
    filter(!is.na(e)) |>
    group_by(scenario, rule, what) |>
    mutate(p = percent_rank(e)) |>
    group_by(scenario, rep) |>
    summarise(dev = max(abs(p - 0.5)), .groups = "drop") |>
    group_by(scenario) |>
    slice_min(dev, n = 1, with_ties = FALSE) |>
    ungroup()
}

avg_cells <- c("T1_R15_r2_p70_uninf", "T2_R15_r2_p70_uninf",
               "T1_geo_r3_p70_log_reg", "T1_R15_r2_full_uninf")
avg_err <- tabs$avg |>
  filter(scenario %in% avg_cells, route == "refit", rule %in% rules) |>
  left_join(tabs$scenarios |> select(scenario, truth_ne, truth_ec50r),
            by = "scenario") |>
  transmute(scenario, rep, rule, ne = ne_q50 / truth_ne - 1,
            ec50r = ec50r_q50 / truth_ec50r - 1) |>
  tidyr::pivot_longer(c(ne, ec50r), names_to = "what", values_to = "e")
avg_pick <- typical_rep(avg_err)

a_cells <- sprintf("A_D1_%s_%s_uninf", rep(c("lo", "mid", "hi"), 2),
                   rep(c("k03", "k10"), each = 3))
a_err <- tabs$a_eq |>
  filter(scenario %in% a_cells, stage == "primary") |>
  left_join(tabs$a_scenarios |> select(scenario, truth_ne), by = "scenario") |>
  transmute(scenario, rep, rule = "none", what = "ne",
            e = ne_q50 / truth_ne - 1)
a_pick <- typical_rep(a_err)

fit_path <- function(scenario, rep, stage) {
  p <- file.path(fit_root, scenario, sprintf("rep_%03d_%s.rds", rep, stage))
  if (!file.exists(p)) stop("missing fit ", p, call. = FALSE)
  p
}

# A grid on the fitted predictor and its concentrations.
curve_grid <- function(x, n = 300) {
  sc <- reporting_scale(x)
  dat <- equation_fits(x)[[1]]$data
  if (identical(sc$x_fit, "log1p")) {
    z <- seq(0, max(dat$log_conc), length.out = n)
    return(list(newdata = data.frame(log_conc = z), conc = sc$xform(z)))
  }
  conc <- seq(0, max(dat$conc), length.out = n)
  list(newdata = data.frame(conc = conc), conc = conc)
}

fit_data <- function(x) {
  sc <- reporting_scale(x)
  dat <- equation_fits(x)[[1]]$data
  conc <- if (identical(sc$x_fit, "log1p")) sc$xform(dat$log_conc) else dat$conc
  data.frame(conc = conc, response = dat$response)
}

epred <- function(fit, newdata) {
  brms::posterior_epred(fit, newdata = newdata)
}

band <- function(m, conc) {
  q <- apply(m, 2, stats::quantile, probs = c(0.5, 0.025, 0.975), names = FALSE)
  data.frame(conc = conc, q50 = q[1, ], q025 = q[2, ], q975 = q[3, ])
}

spec_of <- function(row) {
  s <- as.list(row)
  if (is.na(s$x_fit)) s$x_fit <- "recorded"
  s
}

# One dataset of a model-average cell on the refit route: each equation's
# median curve, and the average under each rule rebuilt from its draw index.
average_example <- function(scenario, rep) {
  x <- readRDS(fit_path(scenario, rep, "refit"))
  sc <- reporting_scale(x)
  tab <- sampling_table(x)
  est <- part2_all_estimates(x, sc$xform, cores)[tab$model]
  ctl <- weight_controls(x)
  grid <- curve_grid(x)
  draws <- parallel::mclapply(tab$model, function(m) {
    epred(bayesnec:::pull_equation(x, m)$fit, grid$newdata)
  }, mc.cores = cores)
  names(draws) <- tab$model
  rows <- tabs$avg |>
    filter(scenario == !!scenario, rep == !!rep, route == "refit",
           rule %in% rules)
  stopifnot(nrow(rows) == length(rules))
  avg <- list()
  wts <- list()
  for (i in seq_len(nrow(rows))) {
    row <- rows[i, ]
    index <- part2_rule_index(x, est, tab, row, ctl)
    for (what in c("ne", "ec50r")) {
      got <- summarise_draws(mix_draws(est, index, what))[["q50"]]
      want <- row[[paste0(what, "_q50")]]
      if (!isTRUE(all.equal(got, want, tolerance = 1e-10))) {
        stop(scenario, " rep ", rep, " rule ", row$rule, ": the rebuilt ",
             what, " ", got, " differs from the stored ", want, call. = FALSE)
      }
    }
    used <- names(index)[lengths(index) > 0L]
    mixed <- do.call(rbind, lapply(used, function(m) {
      draws[[m]][index[[m]], , drop = FALSE]
    }))
    avg[[row$rule]] <- cbind(rule = row$rule, band(mixed, grid$conc))
    wts[[row$rule]] <- data.frame(rule = row$rule, model = names(index),
                                  weight = lengths(index) / nrow(mixed))
  }
  eq_tab <- tabs$eq |>
    filter(scenario == !!scenario, rep == !!rep, route == "refit") |>
    select(model, div_ratio, wi_full, stage, pass_p0125, pass_p20000,
           ne_q50, ec50r_q50)
  stopifnot(setequal(eq_tab$model, tab$model),
            isTRUE(all.equal(eq_tab$div_ratio,
                             tab$div_ratio[match(eq_tab$model, tab$model)])))
  eq_curves <- bind_rows(lapply(tab$model, function(m) {
    data.frame(model = m, conc = grid$conc,
               q50 = apply(draws[[m]], 2, stats::median))
  }))
  spec <- spec_of(tabs$scenarios[tabs$scenarios$scenario == scenario, ])
  list(
    scenario = scenario, rep = rep,
    data = fit_data(x),
    truth = data.frame(conc = grid$conc, mean = part2_mean(grid$conc, spec)),
    truth_est = c(ne = spec$truth_ne, ec10 = spec$truth_ec10,
                  ec50r = spec$truth_ec50r),
    avg = bind_rows(avg),
    weights = bind_rows(wts),
    estimates = rows |> select(rule, weight_removed, ne_q50, ne_q025, ne_q975,
                               ec50r_q50, ec50r_q025, ec50r_q975),
    eq = mutate(eq_tab, lower_asymptote = model %in% lower_asymptote),
    eq_curves = eq_curves
  )
}

# One dataset of a single-equation cell: the nec4param curve, and its nec and
# beta draws with the divergent transitions marked.
single_example <- function(scenario, rep) {
  x <- readRDS(fit_path(scenario, rep, "primary"))
  e <- equation_estimates(x)
  stored <- tabs$a_eq |>
    filter(scenario == !!scenario, rep == !!rep, stage == "primary")
  got <- summarise_draws(e$draws$ne)[["q50"]]
  if (!isTRUE(all.equal(got, stored$ne_q50, tolerance = 1e-10))) {
    stop(scenario, " rep ", rep, ": the NEC ", got, " differs from the stored ",
         stored$ne_q50, call. = FALSE)
  }
  grid <- curve_grid(x)
  pars <- posterior::as_draws_df(x$fit) |>
    as.data.frame() |>
    select(chain = .chain, iteration = .iteration, nec = b_nec_Intercept,
           beta = b_beta_Intercept)
  div <- brms::nuts_params(x$fit) |>
    filter(Parameter == "divergent__") |>
    transmute(chain = Chain, iteration = Iteration, divergent = Value == 1)
  pars <- left_join(pars, div, by = c("chain", "iteration"))
  stopifnot(!anyNA(pars$divergent), sum(pars$divergent) == stored$n_div)
  spec <- spec_of(tabs$a_scenarios[tabs$a_scenarios$scenario == scenario, ])
  list(
    scenario = scenario, rep = rep, pos = spec$pos, k = spec$k,
    data = fit_data(x),
    truth = data.frame(conc = grid$conc, mean = part2_mean(grid$conc, spec)),
    truth_nec = spec$nec,
    curve = band(epred(x$fit, grid$newdata), grid$conc),
    nec = stats::setNames(c(stored$ne_q50, stored$ne_q025, stored$ne_q975),
                          c("q50", "q025", "q975")),
    div_ratio = stored$div_ratio,
    draws = pars
  )
}

averages <- lapply(seq_len(nrow(avg_pick)), function(i) {
  cat("average", avg_pick$scenario[i], "rep", avg_pick$rep[i], "\n")
  average_example(avg_pick$scenario[i], avg_pick$rep[i])
})
names(averages) <- avg_pick$scenario
singles <- lapply(seq_len(nrow(a_pick)), function(i) {
  cat("single", a_pick$scenario[i], "rep", a_pick$rep[i], "\n")
  single_example(a_pick$scenario[i], a_pick$rep[i])
})
names(singles) <- a_pick$scenario

dir.create("data/examples", showWarnings = FALSE)
saveRDS(list(averages = averages, singles = singles,
             picks = bind_rows(avg_pick, a_pick),
             session = list(bayesnec_sha =
                              utils::packageDescription("bayesnec")$RemoteSha,
                            loo = as.character(utils::packageVersion("loo")),
                            date = format(Sys.Date()))),
        "data/examples/example_fits.rds")
cat("written data/examples/example_fits.rds\n")
