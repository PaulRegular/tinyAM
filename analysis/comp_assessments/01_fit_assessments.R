# Run from the tinyAM repository root. Use one worker for a serial run.
root <- "analysis/comp_assessments"
pkgload::load_all(".", quiet = TRUE, export_all = FALSE)
source(file.path(root, "R", "run_assessments.R"))
translation_tier <- "curated"
workers <- 10L
timeout <- 20 * 60  # Seconds per assessment. Use Inf for no deadline.

## Select the manuscript cases or the preliminary batch ----
if (translation_tier == "curated") {
  database <- read_database(release = .saio_comparison_release)
  assessment_ids <- .manuscript_stocks()$assessment_id
} else {
  database <- read_database()
  assessment_ids <- intersect(list_translations(translation_tier)$assessment_id,
                              database$assessments$assessment_id)
}

## Check observations without fitting ----
readiness <- observation_readiness(database, assessment_ids, translation_tier)
results_dir <- .assessment_results(translation_tier)
dir.create(results_dir, showWarnings = FALSE, recursive = TRUE)
write.csv(readiness, file.path(results_dir, "observation_readiness.csv"),
  row.names = FALSE, na = "")
readiness[c("assessment_id", "tinyAM_check_tam_data_passes", "missing_items")]

## Fit and checkpoint each assessment before rendering anything ----
previous_plan <- future::plan(future::multisession, workers = workers)
runs <- tryCatch(
  run_assessments(assessment_ids, database = database, tier = translation_tier,
    cache = TRUE, save_results = TRUE, timeout = timeout),
  finally = future::plan(previous_plan)
)
.assessment_save_rds(runs, file.path(.assessment_cache_root(translation_tier, database),
  "assessment_runs.rds"))
table(attr(runs, "diagnostics")$status)
