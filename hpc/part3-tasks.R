# Write the Part 3 task files into hpc/part3-tasks/.
#
#   Rscript hpc/part3-tasks.R [<datasets per scenario> <block size>]
source("R/simulate.R"); source("R/rules.R"); source("R/part3_sim.R")
args <- as.integer(commandArgs(trailingOnly = TRUE))
n_rep <- if (length(args) >= 1) args[1] else 50L
block <- if (length(args) >= 2) args[2] else 5L
design <- part2_read_design("data/part2/design.rds")
sc <- part3_scenarios(design)
blocks <- function(route, scenarios, n, size) {
  from <- seq(1L, n, by = size)
  g <- expand.grid(from = from, scenario = scenarios, stringsAsFactors = FALSE)
  data.frame(route = route, scenario = g$scenario, from = g$from,
             to = pmin(g$from + size - 1L, n))
}
out <- "hpc/part3-tasks"
dir.create(out, showWarnings = FALSE)
w <- function(x, name) {
  utils::write.table(x, file.path(out, name), quote = FALSE, row.names = FALSE,
                     col.names = FALSE)
}
g5 <- sc$group <= 5
w(data.frame(route = "S", scenario = sc$scenario[g5], from = 1L, to = 1L), "pilot.txt")
w(blocks("S", sc$scenario[sc$group <= 2], n_rep, block), "prod1.txt")
w(blocks("S", sc$scenario[sc$group >= 3 & g5], n_rep, block), "prod2.txt")
# Group 6, the Gamma scenarios, added after the first arrays were submitted.
w(data.frame(route = "S", scenario = sc$scenario[sc$group == 6], from = 1L, to = 1L),
  "pilot6.txt")
w(blocks("S", sc$scenario[sc$group == 6], n_rep, block), "prod3.txt")
w(blocks("R", c("B_T1", "B_T2"), 100L, 5L), "armB_rules.txt")
