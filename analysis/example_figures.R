# Figures of the true curves and of example fits, for notes/results-to-date.md.
#
#   R_LIBS=<library built at Config/bayesnec_sha> Rscript analysis/example_figures.R [<dir>]
#
# Simulates one dataset of each design and reads data/examples/example_fits.rds
# and example_draws.rds, written by analysis/example_fits.R and
# analysis/example_draws.R. Writes notes/figures/results_true_curves.png,
# results_example_draws.png and results_fits_*.png, or into <dir>.
args <- commandArgs(trailingOnly = TRUE)
out <- if (length(args)) args[1] else "notes/figures"
for (f in c("R/rules.R", "R/average.R", "R/simulate.R", "R/part2_average.R", "R/part2_fit.R",
            "R/part3_sim.R", "R/part4_sim.R", "R/part4_sbc.R", "R/part5_sbc.R",
            "R/logaxis.R", "R/dense.R", "R/priorset.R", "R/families.R",
            "R/results_data.R", "R/results_plots.R")) {
  source(f)
}
save <- function(fig, name, width, height) {
  ggplot2::ggsave(file.path(out, name), fig, width = width, height = height, dpi = 200,
                  bg = "white")
  cat("Wrote", file.path(out, name), "\n")
}
design <- part2_read_design()
ex <- readRDS("data/examples/example_fits.rds")
save(fig_true_curves(design), "results_true_curves.png", 8.5, 10.5)
save(fig_example_draws(readRDS("data/examples/example_draws.rds"), design),
     "results_example_draws.png", 9, 8)
save(fig_fits_average(ex), "results_fits_average.png", 10, 12)
save(fig_fits_single(ex, design), "results_fits_single.png", 9, 6)
save(fig_fits_draws(ex, design), "results_fits_draws.png", 9, 6)
