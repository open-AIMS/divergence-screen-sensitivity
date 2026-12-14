# Figures for notes/results-to-date.md, from the collated tables.
#
#   R_LIBS=<library built at Config/bayesnec_sha> Rscript analysis/results_figures.R [<dir>]
#
# Writes notes/figures/results_*.png, or into <dir>. The summaries are those
# of R/results_data.R and the figures those of R/results_plots.R, which the
# article draws itself.
args <- commandArgs(trailingOnly = TRUE)
out <- if (length(args)) args[1] else "notes/figures"
for (f in c("R/simulate.R", "R/rules.R", "R/part2_average.R", "R/part3_sim.R",
            "R/part4_sim.R", "R/part4_sbc.R", "R/part4_score.R", "R/part5_sbc.R",
            "R/logaxis.R", "R/dense.R", "R/priorset.R", "R/sbc2.R", "R/guard.R",
            "R/recfit.R", "R/families.R", "R/betaprior.R", "R/stacking.R",
            "R/results_data.R", "R/results_plots.R")) {
  source(f)
}
save <- function(fig, name, width, height) {
  ggplot2::ggsave(file.path(out, name), fig, width = width, height = height, dpi = 200,
                  bg = "white")
  cat("Wrote", file.path(out, name), "\n")
}
design <- part2_read_design()
avg <- results_averages(design)
cells <- results_cells(avg)
rec <- results_records()
pr <- results_sbc()

save(fig_average(cells, "T1"), "results_average_t1.png", 10, 12)
save(fig_average(cells, "T2"), "results_average_t2.png", 8.5, 12)
save(fig_stacking(results_stacking()), "results_stacking.png", 10, 5.5)
save(fig_average_box(avg), "results_average_box.png", 8, 10)
save(fig_divergent_share(results_equations(design)), "results_divergent_share.png", 9, 7.5)
save(fig_single_equation(results_single(design)), "results_single_equation.png", 7.5, 5)
save(fig_sbc_by_share(pr), "results_sbc_by_share.png", 10, 6.5)
save(fig_sbc_families(results_sbc(families = TRUE)), "results_sbc_families.png", 7.5, 9)
save(fig_betaprior(results_betaprior(design)), "results_betaprior.png", 10, 4.6)
save(fig_records(rec), "results_records.png", 10, 12)
save(fig_limits_summary(cells, results_by_limit(results_estimates(avg)), rec),
     "results_limits_summary.png", 9, 7)
save(fig_limits_by_design(cells, "weight", "Median weight removed (%)"),
     "results_limits_weight.png", 10, 11)
save(fig_limits_by_design(cells, "ne", "Median N(S)EC error (%)", "T1"),
     "results_limits_nsec.png", 10, 11)
save(fig_limits_by_design(cells, "ec10", "Median EC10 error (%)"), "results_limits_ec10.png",
     10, 11)
save(fig_limits_by_design(cells, "ec50r", "Median range EC50 error (%)"),
     "results_limits_ec50.png", 10, 11)
