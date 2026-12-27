# Reproducing the archived comparisons

The [study workflow](../README.md) uses packaged translations and the
`saio-2026-12-23-digitization` release. The checks here use independent
fits made with earlier stock scripts. Keep these separate from new fits.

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

Return to the current checkout. Run each check from its root in a fresh
R session with the same release.

- `source("analysis/comp_assessments/tests/test_paper_comparisons.R")`
  verifies the order and outcomes of all 41 cases in Table S1, including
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
  inferential comparisons. Northern cod uses separate checks for yield
  and production because the current recipe uses midyear catch weights.

The original manuscript fits predate the data release. The rows in all
five tables for the 41 manuscript cases were checked against the published
release. [Table S1](../results/tables/table_s1.csv) retains the original fit
identifiers in `fit_database_ref` and `fit_database_key`. This equivalence
check covers that batch only.

## Preliminary translations

The other 63 preliminary recipes were checked against tinyAM `9b565221`
with the same release. Prepared inputs, settings and comparison definitions
agreed for all 63. For all 59 returned fits, objectives, fitted values,
uncertainties and comparisons matched at zero tolerance. Run times, code
revisions and R environments were excluded.

| Original outcome | Count | Cases needing attention |
|---|---:|---|
| Converged | 53 | Check diagnostics and agreement before use. |
| Failed numerical checks | 6 | DFO 3Ps cod, southern Gulf fall herring and winter flounder, NAFO 3LNO American plaice, NEFSC pollock and NOAA Acadian redfish. |
| Fit failed | 3 | Northern mackerel had a row replacement error. Faroe ling and sandeel Area 4 had non-finite gradients. |
| Synthetic data only | 1 | Southern Argentine hake was absent from this release. |

See the [translation checks](../../translation_checks/README.md) for
current preparation and stock-specific checks.

## Source history

- The [initial manifest](saio_initial_migration.json) records the byte
  counts and SHA-256 hashes of the canonical tables transferred to SAIO
  from [tinyAM `34470212`](https://github.com/PaulRegular/tinyAM/tree/34470212e1102f3f31bf3f08c26a8a72a985c948/analysis/comp_assessments).
  [SAIO `849a4a55`](https://github.com/PaulRegular/saio/tree/849a4a559835dc6117575dbf5a5e32f77a39de02)
  preserves the five reviewed-example tables from tinyAM `78f3d347`.
- SAIO reconciled 30 [older source reviews](https://github.com/PaulRegular/saio/tree/4b347a10b95e8d1f9b3d34156bf58ed63c82f775/source_reviews/legacy_main).
  Later recoveries supersede the older coverage counts. The inventory
  label `tinyam_surveys` became `recovered_survey_coverage`. On 3 November
  2026 the [translation notes](../translation_notes/README.md) retained
  additional model decisions and trials from SAIO `e723863`.
- For the historical 28-stock comparison, source `R/read_database.R` in
  this study and use `read_database(revision = "c36cc22df29dc0efb9a96b7e2500caf4bec36c86")`.
  Set `SAIO_REPO` to the SAIO checkout. If the data are absent locally,
  use `git lfs fetch origin <sha>` in that checkout. Keep these records
  separate from the manuscript release.

Preserve each source's attribution and reuse terms. The
[code licence](https://github.com/PaulRegular/saio/blob/main/CODE_LICENSE.md)
covers code originating in tinyAM. Third-party assessment materials
retain their own terms.
