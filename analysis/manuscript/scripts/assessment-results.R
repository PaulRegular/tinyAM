# Run from analysis/manuscript to read the tables behind the heatmap and trends.
assessment_tables <- "../comp_assessments/results/tables"
cases <- read.csv(file.path(assessment_tables, "table_s1.csv"), fileEncoding = "UTF-8")
cells <- read.csv(file.path(assessment_tables, "comparison_summary.csv"), fileEncoding = "UTF-8")
stopifnot(
  "Review the SAIO release links and audit description in both documents." =
    identical(unique(cases$database_ref), "saio-2026-12-19-audit")
)

## Assessment coverage ----
passed <- subset(cases, outcome == "Converged")
regions <- table(passed$ocean)
not_fit <- subset(cases, outcome == "Not fit")
n_attempted <- nrow(cases) - nrow(not_fit)
failed <- subset(cases, outcome == "Failed checks")
timeout <- subset(cases, outcome == "Timed out")
# These statements are shared by the article and Table S1.
stopifnot(all(cases$ocean[cases$outcome != "Converged"] == "Northeast Pacific"),
          identical(failed$assessment_id, "afsc_alaska_plaice_bsai_2024"),
          identical(timeout$assessment_id, "afsc_pop_bsai_2024"))

# The reason for stopping before optimization comes from the stock reviews.
unverified <- c("afsc_cod_ai_2024", "afsc_arrowtooth_flounder_bsai_2022", "dfo_pop_bc_2023")
observation <- c("dfo_herring_sog_2025", "dfo_petrale_bc_2024")
stopifnot(
  identical(cases$number, seq_len(nrow(cases))), !anyDuplicated(cases$assessment_id),
  !anyNA(cases$scientific_name), setequal(not_fit$assessment_id, c(unverified, observation)),
  all(cases$outcome %in% c("Converged", "Not fit", "Failed checks", "Timed out")),
  all(cells$comparison_status %in% c("matched", "approximate", "unavailable", "non_equivalent")),
  setequal(cells$assessment_id, passed$assessment_id),
  setequal(cells$metric, c("ssb", "recruitment", "abundance", "F_bar")),
  all(table(cells$assessment_id, cells$metric) == 1)
)

## Agreement across stocks ----
# Check the classification of every heatmap cell against Table S1.
series_status <- as.matrix(cases[c("ssb", "recruitment", "abundance", "F_bar")])
cell_index <- cbind(cells$number, match(cells$metric, colnames(series_status)))
stopifnot(
  all(cells$assessment_id == cases$assessment_id[cells$number]),
  all(cells$ocean == cases$ocean[cells$number]),
  all(cells$comparison_status == series_status[cell_index])
)
usable <- subset(cells, comparison_status %in% c("matched", "approximate"))
definitions <- table(usable$comparison_status)
stopifnot(all(usable$n > 1), all(is.finite(usable$median_absolute_percent_difference)),
          all(is.finite(usable$trend_correlation)))

# Each stock contributes one value per comparable quantity, regardless of series length.
differences <- with(usable, tapply(median_absolute_percent_difference, metric, median))
correlations <- with(usable, tapply(trend_correlation, metric, median))
by_ocean <- with(usable, tapply(median_absolute_percent_difference, list(ocean, metric), median))
cor_by_ocean <- with(usable, tapply(trend_correlation, list(ocean, metric), median))
ssb_region <- by_ocean[, "ssb"]
# Revisit the interpretation if the regional pattern or the assessment families change.
ne_models <- subset(cases, ocean == "Northeast Atlantic")
stopifnot(all(grepl("SAM", ne_models$model_family)),
          all(by_ocean["Northeast Atlantic", ] == apply(by_ocean, 2, min)),
          all(cor_by_ocean["Northeast Atlantic", ] == apply(cor_by_ocean, 2, max)))
diff_range <- sprintf("%.1f", range(differences))
cor_range <- sprintf("%.2f", range(correlations))
ssb_pct <- setNames(sprintf("%.1f", ssb_region), names(ssb_region))
