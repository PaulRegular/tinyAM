# Run from the repository root after the complete curated batch.
# Build Table S1 and the stock comparison summary from the saved results.
library(dplyr)
library(tidyr)
library(readr)

## 1. Check coverage, provenance and matching quantities ----
root <- "analysis/comp_assessments"
pkgload::load_all(".", quiet = TRUE, export_all = FALSE)
source(file.path(root, "R", "run_assessments.R"))
plot_database <- if (exists("database", inherits = FALSE)) database else
  read_database(release = .saio_comparison_release, tables = c("stocks", "assessments"))
overview <- .assessment_overview("curated", plot_database)
if (!identical(plot_database$database_release, .saio_comparison_release)) {
  cli::cli_abort("Use the manuscript SAIO release {.val {.saio_comparison_release}} for Table S1.")
}
checks <- overview$checks
# Keep the fit provenance when reporting the verified equivalent published data.
if (!is.null(checks$database_key) &&
    !identical(unique(checks$database_key), plot_database$database_key)) {
  checks <- checks |>
    mutate(fit_database_ref = database_ref, fit_database_key = database_key,
           database_ref = plot_database$database_ref, database_key = plot_database$database_key,
           database_revision = plot_database$commit)
}
estimates <- overview$estimates
metrics <- overview$metrics
cases <- assessment_plot_stocks(plot_database$assessments, plot_database$stocks,
  checks$assessment_id, manuscript = TRUE)
stopifnot(identical(cases$number, 1:41))

## 2. Assemble Table S1 and the stock comparison summary ----
table_s1 <- cases |>
  select(number, assessment_id, short_name, stock, scientific_name, ocean, translation_note) |>
  left_join(plot_database$assessments |>
              select(assessment_id, assessment_year, model_family, assessment_url),
            by = "assessment_id") |>
  left_join(checks, by = "assessment_id") |>
  mutate(reason = trimws(gsub("[[:space:]\u2139]+", " ", reason)),
         outcome = recode(status, translation_failed = "Not fit",
                          not_converged = "Failed checks", timed_out = "Timed out",
                          converged = "Converged")) |>
  left_join(estimates |>
              select(assessment_id, metric, comparison_status) |>
              pivot_wider(names_from = metric, values_from = comparison_status),
            by = "assessment_id") |>
  relocate(assessment_year, model_family, outcome, all_of(metrics), .before = translation_note)
stock_comparison <- table_s1 |>
  select(number, assessment_id, stock, scientific_name, ocean, model_family,
         assessment_year, assessment_url) |>
  inner_join(estimates, by = "assessment_id") |>
  arrange(number, match(metric, metrics))
usable <- stock_comparison |> filter(comparison_status %in% c("matched", "approximate"))
stopifnot(all(usable$n > 1), all(is.finite(usable$trend_correlation)),
          all(is.finite(usable$median_absolute_percent_difference)))
print(with(table_s1, table(ocean, outcome)))
print(with(stock_comparison, table(metric, comparison_status)))
print(usable |>
        summarise(stocks = n(), difference = median(median_absolute_percent_difference),
                  correlation = median(trend_correlation), .by = metric))
print(usable |>
        summarise(stocks = n(), difference = median(median_absolute_percent_difference),
                  correlation = median(trend_correlation), .by = c(ocean, metric)))

## 3. Export the manuscript tables ----
table_dir <- file.path(root, "results", "tables")
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
write_csv(table_s1, file.path(table_dir, "table_s1.csv"), na = "")
write_csv(stock_comparison, file.path(table_dir, "comparison_summary.csv"), na = "")
