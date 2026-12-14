# Draws of two lower-asymptote equations in the first fits of two example
# datasets, for the article's illustration of where divergent transitions arise.
#
#   R_LIBS=~/R/lib-divsens-d7dc65e8 Rscript analysis/example_draws.R
#
# Reads the fits from EXAMPLE_FITS (default ignore/examples/fits/, a copy of
# <scratch>/divsens/priorset/fits/) and writes data/examples/example_draws.rds.
# Needs no loo version, because no average is rebuilt.
suppressPackageStartupMessages({
  library(dplyr)
  library(bayesnec)
})
for (f in c("R/rules.R", "R/average.R", "R/simulate.R", "R/part2_average.R")) {
  source(f)
}
set.seed(20261214)
fit_root <- Sys.getenv("EXAMPLE_FITS", "ignore/examples/fits")
tabs <- readRDS("data/priorset/priorset_tables.rds")

# The datasets of the model-average examples, and the equation of each truth's shape.
examples <- data.frame(
  scenario = c("T1_R15_r2_p70_uninf", "T2_R15_r2_p70_uninf"),
  model = c("nec4param", "ecxll4"),
  location = c("nec", "ec50")
)
picks <- readRDS("data/examples/example_fits.rds")$picks
examples$rep <- picks$rep[match(examples$scenario, picks$scenario)]
stopifnot(!anyNA(examples$rep))
n_div_curves <- 100
n_other_curves <- 200

one_example <- function(scenario, rep, model, location) {
  path <- file.path(fit_root, scenario, sprintf("rep_%03d_primary.rds", rep))
  if (!file.exists(path)) stop("missing fit ", path, call. = FALSE)
  x <- readRDS(path)
  sc <- reporting_scale(x)
  fit <- bayesnec:::pull_equation(x, model)$fit
  dat <- fit$data
  stopifnot(identical(sc$x_fit, "recorded"), "conc" %in% names(dat))
  pars <- posterior::as_draws_df(fit) |>
    as.data.frame() |>
    transmute(chain = .chain, iteration = .iteration,
              location = .data[[paste0("b_", location, "_Intercept")]],
              beta = b_beta_Intercept)
  div <- brms::nuts_params(fit) |>
    filter(Parameter == "divergent__") |>
    transmute(chain = Chain, iteration = Iteration, divergent = Value == 1)
  pars <- left_join(pars, div, by = c("chain", "iteration"))
  stored <- tabs$eq |>
    filter(scenario == !!scenario, rep == !!rep, route == "primary", model == !!model)
  stopifnot(nrow(stored) == 1, !anyNA(pars$divergent),
            isTRUE(all.equal(mean(pars$divergent), stored$div_ratio)))
  conc <- seq(0, max(dat$conc), length.out = 300)
  m <- brms::posterior_epred(fit, newdata = data.frame(conc = conc))
  # Plot a random sample of the divergent draws and of the others.
  pick <- function(i, n) if (length(i) <= n) i else sample(i, n)
  keep <- c(pick(which(pars$divergent), n_div_curves),
            pick(which(!pars$divergent), n_other_curves))
  curves <- bind_rows(lapply(keep, function(i) {
    data.frame(draw = i, divergent = pars$divergent[i], conc = conc, mean = m[i, ])
  }))
  spec <- as.list(tabs$scenarios[tabs$scenarios$scenario == scenario, ])
  if (is.na(spec$x_fit)) spec$x_fit <- "recorded"
  list(scenario = scenario, rep = rep, model = model, location = location,
       data = data.frame(conc = dat$conc, response = dat$response),
       truth = data.frame(conc = conc, mean = part2_mean(conc, spec)),
       top = spec$top, div_ratio = stored$div_ratio,
       draws = pars, curves = curves,
       levels = sort(unique(dat$conc)))
}

out <- lapply(seq_len(nrow(examples)), function(i) {
  with(examples[i, ], one_example(scenario, rep, model, location))
})
names(out) <- examples$model
saveRDS(list(examples = out,
             session = list(bayesnec_sha = utils::packageDescription("bayesnec")$RemoteSha,
                            date = as.character(Sys.Date()))),
        "data/examples/example_draws.rds")
cat("Wrote data/examples/example_draws.rds\n")
