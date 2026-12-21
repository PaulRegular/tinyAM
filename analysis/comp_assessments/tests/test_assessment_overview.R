# Exercise the export guards using the tracked tables, without refitting or
# touching local caches. The raw inputs use the same diagnostic and metric fields.
local({
  root <- "analysis/comp_assessments"
  sys.source(file.path(root, "R", "translation_registry.R"), envir = environment())
  tables <- file.path(root, "results", "tables")
  cases <- readr::read_csv(file.path(tables, "table_s1.csv"), show_col_types = FALSE)
  estimates <- readr::read_csv(file.path(tables, "comparison_summary.csv"), show_col_types = FALSE)
  # Construct paired years with each published mean absolute difference.
  series <- estimates[rep(seq_len(nrow(estimates)), estimates$n),
    c("assessment_id", "metric", "comparison_status", "unit")]
  series$year <- rep(estimates$terminal_year, estimates$n) - sequence(estimates$n) + 1
  series$source <- 0
  series$tinyAM <- rep(estimates$mean_absolute_difference, estimates$n)
  database <- list(database_key = unique(cases$database_key))
  .assessment_root <- tempfile("overview-")
  on.exit(unlink(.assessment_root, recursive = TRUE), add = TRUE)
  for (tier in c("curated", "preliminary")) {
    folder <- .assessment_results(tier)
    dir.create(folder, recursive = TRUE)
    readr::write_csv(transform(cases, translation_tier = tier), file.path(folder, "fit_diagnostics.csv"))
    readr::write_csv(estimates, file.path(folder, "comparison_summary.csv"))
    readr::write_csv(series, file.path(folder, "population_timeseries.csv"))
    overview <- .assessment_overview(tier, database)
    expected <- if (tier == "curated") dirname(folder) else folder
    stopifnot(identical(overview$figure_dir, file.path(expected, "figures")))
  }

  folder <- .assessment_results("curated")
  diagnostics <- file.path(folder, "fit_diagnostics.csv")
  readr::write_csv(cases[-1, ], diagnostics)
  testthat::expect_error(.assessment_overview("curated", database), "complete curated")
  readr::write_csv(transform(cases, translation_tier = "preliminary"), diagnostics)
  testthat::expect_error(.assessment_overview("curated", database), "translation tier")
  mixed <- cases
  mixed$tinyAM_revision[1] <- "another revision"
  readr::write_csv(mixed, diagnostics)
  testthat::expect_error(.assessment_overview("curated", database), "one tinyAM revision")
  readr::write_csv(cases, diagnostics)
  series$tinyAM[1] <- series$tinyAM[1] + 1e6
  readr::write_csv(series, file.path(folder, "population_timeseries.csv"))
  testthat::expect_error(.assessment_overview("curated", database), "annual comparisons")
  readr::write_csv(estimates[-1, ], file.path(folder, "comparison_summary.csv"))
  testthat::expect_error(.assessment_overview("curated", database), "converged assessment")
})
cat("Assessment export destinations and curated batch checks passed.\n")
