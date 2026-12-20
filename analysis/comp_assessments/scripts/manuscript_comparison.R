# Run from the repository root after the complete curated batch.
# This step reads saved results only. It does not fit models or render dashboards.
library(dplyr)
library(tidyr)
library(readr)

## 1. Check coverage and provenance ----
root <- "analysis/comp_assessments"
source(file.path(root, "R", "read_database.R"))
source(file.path(root, "R", "translation_registry.R"))
source(file.path(root, "R", "plot_stock_order.R"))
translation_tier <- "curated"
database <- read_database(release = "saio-2026-12-19-audit",
                          tables = c("assessments", "stocks"))
results_dir <- .assessment_results(translation_tier)
.assessment_check_results_revision(results_dir, database)
ids <- assessment_translations(translation_tier)$assessment_id
cases <- assessment_plot_stocks(database$assessments, database$stocks, ids,
                                manuscript = TRUE)
checks <- read_csv(file.path(results_dir, "fit_diagnostics.csv"), show_col_types = FALSE)
# The archived batch includes three refits with unchanged package code.
snapshot_revision <- ifelse(checks$assessment_id == "nafo_cod_3m_2026",
                            "6412a0338ea71793c3501d0281c8f25f3c744f4f",
                            "409962b3b1b3c591c73f0388ed5fbe0820e31938")
revised <- c("dfo_american_plaice_4t_2016", "afsc_yellowfin_sole_ebs_2024")
snapshot_revision[checks$assessment_id %in% revised] <- "8b0f1f80486f3e6d775c3da3a7ee6d27c3fdd6e7"
stopifnot(identical(cases$number, 1:41), setequal(ids, checks$assessment_id),
          !anyDuplicated(checks$assessment_id), all(checks$translation_tier == "curated"),
          !anyNA(checks$tinyAM_revision),
          length(unique(checks$tinyAM_revision)) == 1L ||
            identical(checks$tinyAM_revision, snapshot_revision))

# Only these reviewed scripts stop deliberately before fitting. Investigate any
# other translation error instead of counting it as an input limitation.
blocked <- c("dfo_herring_sog_2025", "afsc_cod_ai_2024",
             "afsc_arrowtooth_flounder_bsai_2022", "dfo_petrale_bc_2024", "dfo_pop_bc_2023")
stopifnot(setequal(checks$assessment_id[checks$status == "translation_failed"], blocked),
          all(checks$status %in% c("translation_failed", "not_converged", "timed_out", "converged")))

## 2. Match quantities within converged cases ----
metrics <- c("ssb", "recruitment", "abundance", "F_bar")
estimates <- read_csv(file.path(results_dir, "comparison_summary.csv"), show_col_types = FALSE) |>
  filter(metric %in% metrics)
passed <- checks$assessment_id[checks$status == "converged"]
stopifnot(setequal(estimates$assessment_id, passed),
          !anyDuplicated(estimates[c("assessment_id", "metric")]),
          nrow(estimates) == length(passed) * length(metrics))

## 3. Assemble Table S1 and the data behind the heatmap ----
table_s1 <- cases |>
  select(number, assessment_id, short_name, stock, scientific_name, ocean, translation_note) |>
  left_join(database$assessments |>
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

## 4. Export the manuscript snapshot ----
source(file.path(root, "scripts", "stats_plots.R"))
source(file.path(root, "scripts", "trend_plots.R"))
snapshot <- file.path(root, "snapshots", "2026-12-19-manuscript")
dir.create(snapshot, showWarnings = FALSE)
write_csv(table_s1, file.path(snapshot, "table_s1.csv"), na = "")
write_csv(stock_comparison, file.path(snapshot, "comparison_summary.csv"), na = "")
figures <- file.path(results_dir, "figures", paste0(c("agreement_heatmap", metrics), ".png"))
stopifnot(all(file.copy(figures, snapshot, overwrite = TRUE)))
