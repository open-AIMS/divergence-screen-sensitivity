# Write the task files of the Part 2 pilot and arrays into hpc/part2-tasks/.
#
#   Rscript hpc/part2-tasks.R [<arm A block> <arm B block>]
#
# A line is `route scenario from to`; one array task runs one line.
source("R/simulate.R")
args <- as.integer(commandArgs(trailingOnly = TRUE))
block_a <- if (length(args) >= 1) args[1] else 25L
block_b <- if (length(args) >= 2) args[2] else 5L
n_rep <- 100L
design <- part2_read_design("data/part2/design.rds")
sc <- part2_scenarios(design)
blocks <- function(route, scenarios, size) {
  from <- seq(1L, n_rep, by = size)
  g <- expand.grid(from = from, scenario = scenarios, stringsAsFactors = FALSE)
  data.frame(route = route, scenario = g$scenario, from = g$from,
             to = pmin(g$from + size - 1L, n_rep))
}
out <- "hpc/part2-tasks"
dir.create(out, showWarnings = FALSE)
write_tasks <- function(x, name) {
  utils::write.table(x, file.path(out, name), quote = FALSE, row.names = FALSE,
                     col.names = FALSE)
}
write_tasks(data.frame(route = c("A", "B", "B", "Brefit", "Brefit"),
                       scenario = c("A_D1_mid_k03", "B_T1", "B_T2", "B_T1", "B_T2"),
                       from = 1L, to = c(2L, 1L, 1L, 1L, 1L)), "pilot.txt")
write_tasks(blocks("A", sc$scenario[sc$arm == "A"], block_a), "armA.txt")
write_tasks(blocks("B", sc$scenario[sc$arm == "B"], block_b), "armB.txt")
write_tasks(blocks("Brefit", sc$scenario[sc$arm == "B"], block_b), "armBrefit.txt")
