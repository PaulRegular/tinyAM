# Run from the tinyAM repository root after downloading the SAIO release.
root <- file.path("analysis", "comp_assessments")
translation_tier <- "curated"
workers <- 10L # Use 1L to run one assessment at a time.
timeout <- 20 * 60 # Seconds per assessment; Inf removes the hard deadline.

pkgload::load_all(".", quiet = TRUE)
source(file.path(root, "R", "run_assessment.R"))
database <- read_database()

## Fit and save first ----
source(file.path(root, "scripts", "observation_readiness.R"))
previous_plan <- future::plan(future::multisession, workers = workers)
runs <- tryCatch(
  run_assessments(database = database, tier = translation_tier,
    cache = TRUE, save_results = TRUE, timeout = timeout),
  finally = future::plan(previous_plan)
)
.assessment_save_rds(runs, file.path(.assessment_cache_root(translation_tier, database),
  "assessment_runs.rds"))
cli::cli_inform("Fitting complete. Inspect results/{translation_tier}/fit_diagnostics.csv for failures and timeouts.")

## Render separately; a render failure never loses a fit ----
dashboards <- render_assessment_dashboards(runs)

## Refresh tables and figures from saved results ----
if (translation_tier == "curated") {
  source(file.path(root, "scripts", "manuscript_comparison.R"))
}
source(file.path(root, "scripts", "stats_plots.R"))
source(file.path(root, "scripts", "trend_plots.R"))
