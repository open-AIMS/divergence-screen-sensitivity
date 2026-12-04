# Collate the posterior summaries of `beta` from the betaprior pipeline fits
# and their comparators (hpc/betaprior-beta.R; plan section 5).
#
#   Rscript analysis/betaprior_beta_collate.R [<fetched directory>]
#
# Reads <fetched directory>/beta_post/<scenario>.rds (default ignore/betaprior,
# fetched by `PART_DIR=betaprior hpc/part3-hpc.sh fetch`) for every line of
# hpc/betaprior-tasks/beta.txt, and writes data/betaprior/betaprior_beta.rds, a
# list of `post` (one row per scenario, dataset and equation: quantiles of
# `beta` and `nec` on the fitted axis, and their Spearman correlation over
# the draws) and `meta`. Stops if a scenario or dataset is missing; if a
# betaprior dataset's equations differ from those of its `eq` rows in
# data/betaprior/betaprior_tables.rds, or a comparator dataset lacks an
# equation that receives the derived prior; or if the prior on `beta` of an
# equation differs from the collated `priors` (normal(0, 5) for comparators).
args <- commandArgs(trailingOnly = TRUE)
src <- if (length(args)) args[1] else "ignore/betaprior"
source("R/betaprior.R")
tasks <- utils::read.table("hpc/betaprior-tasks/beta.txt",
                           col.names = c("name", "source", "from", "to"),
                           stringsAsFactors = FALSE)
x <- readRDS("data/betaprior/betaprior_tables.rds")
files <- file.path(src, "beta_post", paste0(tasks$name, ".rds"))
miss <- tasks$name[!file.exists(files)]
if (length(miss)) stop("not fetched: ", paste(miss, collapse = ", "), call. = FALSE)
post <- do.call(rbind, lapply(files, readRDS))

problems <- character()
for (k in seq_len(nrow(tasks))) {
  p <- post[post$scenario == tasks$name[k], ]
  lack <- setdiff(seq(tasks$from[k], tasks$to[k]), p$rep)
  if (length(lack)) {
    problems <- c(problems, paste0(tasks$name[k], ": datasets missing ", toString(lack)))
  }
}
is_bp <- post$source == "betaprior"
eq_bp <- x$eq[x$eq$route == "primary", c("scenario", "rep", "model")]
key <- function(d) paste(d$scenario, d$rep, d$model)
if (!setequal(key(post[is_bp, ]), key(eq_bp))) {
  problems <- c(problems, "betaprior equations differ from the collated eq table")
}
derived <- names(betaprior_width)
for (s in unique(post$scenario[!is_bp])) {
  p <- post[post$scenario == s, ]
  n_derived <- tapply(p$model %in% derived, p$rep, sum)
  if (any(n_derived != length(derived))) {
    problems <- c(problems, paste0(s, ": a dataset lacks an equation of the derived prior"))
  }
}
pr <- x$priors[x$priors$parameter == "beta", c("scenario", "model", "prior")]
m <- merge(post[is_bp, c("scenario", "rep", "model", "prior_beta")], pr,
           by = c("scenario", "model"), all.x = TRUE)
bad <- m[!is.na(m$prior) & (is.na(m$prior_beta) | m$prior_beta != m$prior), ]
if (nrow(bad)) {
  problems <- c(problems, paste0(nrow(bad), " betaprior fits whose prior on beta differs"))
}
cmp_bad <- post[!is_bp & !is.na(post$prior_beta) & post$prior_beta != betaprior_default, ]
if (nrow(cmp_bad)) {
  problems <- c(problems, paste0(nrow(cmp_bad), " comparator fits not under ", betaprior_default))
}
if (length(problems)) stop(paste(problems, collapse = "\n"), call. = FALSE)

dest <- "data/betaprior/betaprior_beta.rds"
saveRDS(list(post = post,
             meta = list(tasks = tasks, n = nrow(post), date = format(Sys.Date()))), dest)
cat("Wrote", dest, ":", nrow(post), "rows,", length(unique(paste(post$scenario, post$rep))),
    "fits\n")
