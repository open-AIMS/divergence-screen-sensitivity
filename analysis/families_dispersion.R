# Dispersion of the negative binomial and beta-binomial records, which sets
# the families designs (plan section 6).
#
#   Rscript analysis/families_dispersion.R <source root>
#
# <source root> is the checkout holding the record fits; their paths relative
# to it and their SHA-256 hashes are in private/record_key.csv. Each record of
# the two families in data/part3/designs.rds is read in place after its hash
# is checked. Writes data/families/dispersion.csv, one row per record (the
# control means stay out of it, on the response scale), prints the medians,
# and stops if they differ from `families_nb`, `families_bb` and
# `families_records` in R/families.R once rounded to two significant figures.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) stop("usage: Rscript analysis/families_dispersion.R <source root>")
root <- args[1]
for (f in c("R/rules.R", "R/average.R", "R/families.R")) source(f)
suppressPackageStartupMessages(library(bayesnec))
cat("bayesnec", utils::packageDescription("bayesnec")$RemoteSha, "\n")
designs <- readRDS("data/part3/designs.rds")$designs
key <- utils::read.csv("private/record_key.csv", stringsAsFactors = FALSE)
ids <- sort(designs$anon_id[designs$family %in% names(families_records)])
rows <- lapply(ids, function(id) {
  k <- key[key$anon_id == id, ]
  path <- file.path(root, k$primary)
  sha <- sub(" .*", "", system2("sha256sum", shQuote(path), stdout = TRUE))
  if (!identical(sha, k$sha_primary)) stop(id, ": the fit's SHA-256 is not the key's")
  families_record_dispersion(id, path)
})
tab <- do.call(rbind, rows)
if (!identical(tab$family, designs$family[match(ids, designs$anon_id)])) {
  stop("a fit's family differs from data/part3/designs.rds")
}
dir.create("data/families", showWarnings = FALSE)
utils::write.csv(tab[, setdiff(names(tab), "control_mean")], "data/families/dispersion.csv",
                 row.names = FALSE)
print(tab[, setdiff(names(tab), "control_mean")], row.names = FALSE)

nb <- tab[tab$family == "negbinomial", ]
bb <- tab[tab$family == "beta_binomial", ]
got <- list(
  negbinomial = list(shape = stats::median(nb$dispersion),
                     top = stats::median(nb$control_mean)),
  beta_binomial = list(phi = stats::median(bb$dispersion),
                       trials = stats::median(bb$trials_median))
)
cat("\nMedians over the records\n")
str(got)
want <- list(negbinomial = families_nb[c("shape", "top")],
             beta_binomial = families_bb[c("phi", "trials")])
same <- function(a, b) isTRUE(all.equal(signif(unlist(a), 2), unlist(b),
                                        check.attributes = FALSE))
bad <- c(if (!same(got$negbinomial, want$negbinomial)) "families_nb",
         if (!same(got$beta_binomial, want$beta_binomial)) "families_bb",
         if (!identical(lapply(families_records, sort),
                        list(negbinomial = sort(nb$anon_id),
                             beta_binomial = sort(bb$anon_id)))) "families_records")
if (length(bad)) stop("update ", paste(bad, collapse = ", "), " in R/families.R")
cat("families_nb, families_bb and families_records agree with the records\n")
