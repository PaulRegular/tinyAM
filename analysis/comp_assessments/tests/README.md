# Checking the manuscript comparisons

The [study workflow](../README.md) uses the packaged translations and the
`saio-2026-12-23-digitization` release. Two tests compare the results with
independent fits from the original stock scripts. They use the assessment
IDs in Table S1 so that new translations do not change the study sample.

## Rebuild the reference fits

Skip this step if `analysis/comp_assessments/results/translation-reference/`
already holds the independent fits. Otherwise open tinyAM commit `34a23514`
in a **separate checkout**. Use a fresh R session at the root of that
checkout. Set `current` to the absolute path of the checkout you are
testing. The two `source()` paths below belong to `34a23514`.

```r
pkgload::load_all(".", export_all = FALSE)
source("analysis/comp_assessments/R/run_assessment.R")
source("analysis/comp_assessments/tests/helper_stock.R")

results <- file.path(current, "analysis/comp_assessments/results")
folder <- file.path(results, "translation-reference")
dir.create(folder, recursive = TRUE, showWarnings = FALSE)
tag <- "saio-2026-12-23-digitization"
db <- read_database(release = tag, database_dir = Sys.getenv(
  "SAIO_DATABASE_DIR", unset = file.path(results, "saio", tag)
))
cases <- read.csv(file.path(results, "tables/table_s1.csv"), fileEncoding = "UTF-8")
ids <- cases$assessment_id[cases$outcome != "Not fit"]
pilot <- "ices_haddock_iceland_2026"
stopifnot(length(ids) == 36L, !anyDuplicated(ids))
for (id in c(ids, pilot)) {
  tier <- if (id == pilot) "preliminary" else "curated"
  record <- read_assessment(id, db)
  ref <- .assessment_worker(record, getwd(), fit = TRUE, timeout = 1200, tier = tier)
  if (id == "afsc_pop_bsai_2024" && ref$diagnostics$status == "timed_out") {
    saveRDS(.test_stock(record)$dat, file.path(folder, paste0(id, "-prepared.rds")))
    next
  }
  stopifnot(ref$diagnostics$status %in% c("converged", "not_converged"))
  saveRDS(ref$fit, file.path(folder, paste0(id, ".rds")))
}
```

## Compare with the reference fits

Return to the current checkout. Run each check from its root in a fresh
R session with the same release.

- `source("analysis/comp_assessments/tests/test_paper_comparisons.R")`
  verifies the order, labels, notes and outcomes of all 41 cases in Table S1, including
  the five reasons for exclusion, the failed numerical check and the
  timeout. It uses the 34 converged archived fits and fresh official
  references to check every summary column for all 136 cells without
  refitting. Unavailable and non-equivalent comparisons are included.
- `source("analysis/comp_assessments/tests/test_package_translations.R")`
  selects the same 36 attempted cases from Table S1 and the preliminary
  Icelandic haddock pilot, even if other assessments join the registry.
  It refits each case with an archived fit and checks data, settings,
  parameters, predictions and uncertainty.
  For Pacific ocean perch a completed archived fit takes precedence over
  the prepared data. If only the latter exist, the test checks inputs
  alone. The Alaska plaice check preserves its nonconvergence and omits
  inferential comparisons. Northern cod and Gulf of Alaska pollock have
  independent yield and production checks because the current recipes
  supply separate catch weights to the model.

The original manuscript fits predate the data release. The rows in all
five tables for the 41 manuscript cases were checked against the published
release. [Table S1](../results/tables/table_s1.csv) retains the original fit
identifiers in `fit_database_ref` and `fit_database_key`. This equivalence
check covers that batch only.

For current recipe and source checks, see the [translation checks](../../translation_checks/README.md).
Commit `9604940a` preserves the earlier stock reviews, reference comparisons
and SAIO transfer manifest. The [SAIO source reviews](https://github.com/PaulRegular/saio/tree/main/data-raw/source_reviews)
document the official assessments. Preserve the attribution and reuse
terms of the original sources.
