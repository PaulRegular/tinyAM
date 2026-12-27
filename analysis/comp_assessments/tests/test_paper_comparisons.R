# Check the published comparison table without fitting or replacing any results.
# See "Check the migration" in the comparison README for the archived fits.
pkgload::load_all(".", quiet = TRUE, export_all = FALSE)
source("analysis/comp_assessments/R/read_database.R")

root <- "analysis/comp_assessments/results"
paper <- read.csv(file.path(root, "tables", "comparison_summary.csv"), fileEncoding = "UTF-8")
cases <- read.csv(file.path(root, "tables", "table_s1.csv"), fileEncoding = "UTF-8")
ids <- cases$assessment_id[cases$status == "converged"]
metrics <- c("ssb", "recruitment", "abundance", "F_bar")
stopifnot(setequal(ids, paper$assessment_id),
  !anyDuplicated(paper[c("assessment_id", "metric")]))
paths <- file.path(root, "translation-reference", paste0(ids, ".rds"))
if (!all(file.exists(paths))) {
  cli::cli_abort("Rebuild the archived fits as described in the comparison README.")
}

database <- read_database(release = "saio-2026-12-23-digitization")
for (i in seq_along(ids)) {
  id <- ids[[i]]
  expected <- paper[paper$assessment_id == id, ]
  fit <- readRDS(paths[[i]])
  stopifnot(isTRUE(fit$is_converged), setequal(expected$metric, metrics))
  official <- make_tam_ref(id, database = database)
  result <- compare_estimates(fit, reference = official)
  actual <- result$summary[match(expected$metric, result$summary$metric), ]
  stopifnot(!anyDuplicated(result$summary$metric))
  for (column in names(actual)) {
    if (!isTRUE(all.equal(actual[[column]], expected[[column]], tolerance = 1e-10))) {
      cli::cli_abort("Review {.val {column}} for {.val {id}} against the paper.")
    }
  }
  cat(id, "matched", nrow(expected), "comparisons\n")
}
print(table(paper$comparison_status))
cat(nrow(paper), "comparisons verified across", length(ids), "assessments.\n")
