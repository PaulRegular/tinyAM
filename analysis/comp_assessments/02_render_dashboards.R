# Render saved fits independently of the fitting step.
root <- "analysis/comp_assessments"
pkgload::load_all(".", quiet = TRUE, export_all = FALSE)
source(file.path(root, "R", "run_assessments.R"))
if (!exists("translation_tier", inherits = FALSE)) translation_tier <- "curated"

## Load the completed batch for the selected SAIO release ----
runs <- .assessment_cached_runs(translation_tier)
if (is.null(runs)) {
  cli::cli_abort("Run {.file 01_fit_assessments.R} for this tier and SAIO release first.")
}

## Create the individual dashboards, manifest and index ----
dashboards <- render_assessment_dashboards(runs)
table(dashboards$status)
