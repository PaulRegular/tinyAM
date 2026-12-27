# Comparing stock assessments with tinyAM

This study compares tinyAM estimates with official assessments. The
[manuscript assessment list](manuscript_assessments.csv) fixes the 41 assessment
IDs, short names and notes for Table S1. The
[package registry](../../inst/translations/registry.csv) can grow as
translations are added or reviewed. The package author, P. Regular,
reviewed the curated entries. Preliminary translations were developed
with OpenAI's GPT-6 model and await author review.

For fitting one stock, editing a model or applying common settings across
stocks, start with the [comparative assessment vignette](../../vignettes/translate-assessments.Rmd).
To reproduce this study, use the workflow below.

## Get the data

Run the scripts in R from the tinyAM repository root. Install the
[Stock Assessment Inputs and Outputs Database (SAIO) package](https://github.com/PaulRegular/saio) with
`pak::pak("PaulRegular/saio")`. Download the
[manuscript release](https://github.com/PaulRegular/saio/releases/tag/saio-2026-12-23-digitization)
once, or set `SAIO_DATABASE_DIR` to its existing folder containing `manifest.csv`.

```r
tag <- "saio-2026-12-23-digitization"
saio::download_database(
  release = tag,
  database_dir = file.path("analysis", "comp_assessments", "results", "saio", tag)
)
```

The analysis can then run offline. The first script reads the five SAIO
tables once. A worker receives only the records for its assigned assessment.

## Reproduce the comparison

Open each script in order. Step 1 uses the manuscript list by default,
with ten workers and a 20-minute limit per assessment. Set `workers <- 1L`
to troubleshoot one assessment at a time. You can rerun the reporting
steps from saved results without repeating the fits.

Use the fitted model for yield and production. Dashboard catch panels
may show reported annual totals or seasonal catch weights. Refit older
Gulf of Alaska pollock runs before using their production estimates.

| Script | What it does |
|---|---|
| [01_fit_assessments.R](01_fit_assessments.R) | Select the manuscript assessments, check input coverage, fit models and save diagnostics and paired estimates. |
| [02_render_dashboards.R](02_render_dashboards.R) | Optionally render dashboards from the saved fits. Open `results/curated/index.html` to inspect them. |
| [03_summary_tables.R](03_summary_tables.R) | Check the complete batch and rebuild [Table S1](results/tables/table_s1.csv) and the [comparison summary](results/tables/comparison_summary.csv). |
| [04_agreement_plots.R](04_agreement_plots.R) | Rebuild the [agreement heatmap](results/figures/agreement_heatmap.png). |
| [05_trend_plots.R](05_trend_plots.R) | Rebuild the [time series](results/figures/) for spawning stock biomass, recruitment, abundance and mean fishing mortality. |

To reproduce the saved PNGs, make the Arial font and the `ragg` package
available before running steps 4 and 5. We verified the five figures on
Windows with `ragg` 1.5.2. Without it, `ggsave()` may use a different
graphics device. Table S1 records the processing time and source revisions,
so those fields can differ between runs.

For a preliminary batch, set `translation_tier <- "preliminary"` in
step 1 and use the same tier for steps 2, 4 and 5. Skip step 3.
Preliminary plots go to `results/preliminary/figures/`.

The [manuscript](../manuscript/README.md) reads the two tables and five
figures. Review them together before updating the paper. The
[manuscript checks](../manuscript/scripts/assessment-results.R) verify
coverage, assessment outcomes and the numerical statements in the text.

The original comparison had **34 converged fits**, five assessments blocked
before fitting, one failed numerical check (Alaska plaice) and one timeout
(Bering Sea and Aleutian Islands Pacific ocean perch). The 136 summary rows
include 110 matched, 18 approximate, four non-equivalent and four unavailable
comparisons. Only matched and approximate series contribute to agreement
statistics. Each stock contributes one value per comparable quantity.
A dagger marks series that use official point estimates read from figures.

## Work with a subset

For a trial, leave `cache` and `save_results` at their default `FALSE`
so the manuscript results stay intact. For example, fit North Sea herring
using the same diagnostics and comparison rules.

```r
pkgload::load_all(".", export_all = FALSE)
source("analysis/comp_assessments/R/run_assessments.R")
id <- "ices_herring_north_sea_2026"
db <- read_database(assessment_id = id, release = "saio-2026-12-23-digitization")
runs <- run_assessments(id, database = db)
runs[[id]]$diagnostics
runs[[id]]$summary
```

Use `tinyAM::list_translations()` to find other IDs. Set
`tier = "preliminary"` for preliminary assessments. A blocked entry has
a note explaining why fitting stops. For an input check only, use
`fit = FALSE`. A direct `run_assessments()` call uses your current future
plan and defaults to no time limit.

## Inspect and verify results

- `cache = TRUE` saves completed attempts in
  `results/<tier>/cache/<SAIO key>/`. Starting another fit runs it again.
  `save_results = TRUE` writes the aggregate CSVs after fitting. Use this for
  complete runs.
- `render_assessment_dashboards(runs)` records skipped, troubleshooting and
  failed renders in `dashboard_manifest.csv` under the same cache folder.
  Models that fail numerical checks may have troubleshooting dashboards.
  They stay excluded from numerical comparisons. Rendering never refits
  a model.
- For a preview of an edited model, use `.view_assessment(edited_fit, runs[[id]])`.
  The preview uses the saved source and the supplied fit.
- With the [archived fits](tests/README.md#rebuild-the-reference-fits),
  run `source("analysis/comp_assessments/tests/test_paper_comparisons.R")`
  to check all 41 outcomes, the five reasons for exclusion and all 136
  comparisons without refitting.
- To revise a recipe, see the [translation protocol](TINYAM_TRANSLATION.md),
  [capability gaps](CAPABILITY_GAPS.md) and
  [translation checks](../translation_checks/README.md).

### Continue a fit from its last estimates

For example, the preliminary 3LNO American plaice fit exceeded the
gradient tolerance. To explore whether another optimization step resolves
the problem, use its fitted parameters as starting values. Keep the
original fit and its diagnostics for comparison.

```r
pkgload::load_all(".", export_all = FALSE)
source("analysis/comp_assessments/R/run_assessments.R")
id <- "nafo_american_plaice_3lno_2021"
db <- read_database(assessment_id = id, release = "saio-2026-12-23-digitization")
first <- run_assessments(id, database = db, tier = "preliminary")[[id]]
continued <- update(first$fit, start_par = first$fit)
tinyAM::check_tam(continued)
.view_assessment(continued, first)
```
