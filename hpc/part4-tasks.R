# Write the Part 4 task files into hpc/part4-tasks/.
#
#   Rscript hpc/part4-tasks.R [<SBC block> <pipeline block>]
#
# SBC draws 1 to 200 of every cell come before draws 201 to 500, and within
# each pass the cells keep the priority order of part4_sbc_cells().
for (f in c("R/simulate.R", "R/rules.R", "R/part3_sim.R", "R/part4_sim.R",
            "R/part4_sbc.R")) source(f)
args <- as.integer(commandArgs(trailingOnly = TRUE))
sbc_block <- if (length(args) >= 1) args[1] else 20L
pipe_block <- if (length(args) >= 2) args[2] else 4L
design <- part2_read_design("data/part2/design.rds")
cells <- part4_sbc_cells()
sc <- part4_scenarios(design)
out <- "hpc/part4-tasks"
dir.create(out, showWarnings = FALSE)
w <- function(x, name) {
  utils::write.table(x, file.path(out, name), quote = FALSE, row.names = FALSE,
                     col.names = FALSE)
}
blocks <- function(route, names, from, to, size) {
  st <- seq(from, to, by = size)
  g <- expand.grid(from = st, name = names, stringsAsFactors = FALSE)
  data.frame(route = route, name = g$name, from = g$from, to = pmin(g$from + size - 1L, to))
}
w(data.frame(route = "P", name = cells$cell, from = 0L, to = 0L), "prep.txt")
w(rbind(blocks("C", cells$cell, 1L, 200L, sbc_block),
        blocks("C", cells$cell, 201L, 500L, sbc_block)), "sbc.txt")
w(data.frame(route = "S", name = sc$scenario, from = 1L, to = 1L), "pipe_pilot.txt")
w(blocks("S", sc$scenario, 1L, 50L, pipe_block), "pipe.txt")
