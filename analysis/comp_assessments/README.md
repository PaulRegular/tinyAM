# Comparing stock assessments with tinyAM

Source data are maintained in the independent **SAIO — Stock Assessment Inputs and Outputs Database**. This folder contains tinyAM translations and comparisons.

## Curated and preliminary translations

- [Curated scripts](scripts/curated/) cover all 41 assessments selected for the manuscript. They include cases blocked before fitting, unsuccessful fits and converged fits, regardless of agreement with the reference.
- [Preliminary scripts](scripts/preliminary/) cover additional translations and alternative specifications outside that comparison.
- [The registry](translations.csv) records the tier and origin of each script. An assessment can have a version in each tier.

Default batches use curated assessments available in the selected SAIO release.
Set `tier = "preliminary"` in `run_assessments()` to run the preliminary batch.
For a single assessment, `run_assessment()` uses the curated version when both
tiers contain the same ID. Move a script and update the registry together after
reviewing the source data, assumptions and comparisons.

The first 20-stock expansion beyond Charbonneau–Keith is tracked in
[expansion_batch_01.csv](expansion_batch_01.csv), using the selected stock units
in SAIO. The registry shows which recipes from that batch have been promoted.
The registry's `source_commit`
records the origin of migrated scripts; new recipes leave it blank and use Git
history and run diagnostics for their model revision. The SAIO data revision
is recorded separately.

The batch register also records translation limitations. `source_readiness_blocked`
means the reviewed source record does not yet support a defensible fit; it does
not establish that data can never be recovered. `reconstruction_pending` means
native observations are present but their age/length, sex, area or removal
definitions still need a reviewed conversion. Neither status counts as a fit.

## 1. Read local SAIO data

Install the SAIO package once in RStudio. Download the latest release before
starting a comparison.

```r
install.packages("pak")
pak::pak("PaulRegular/saio")
saio::download_database()
```

Both tiers read this local compressed copy and verify its files against the
release manifest. You can run fits and plots offline. A single-stock run
scans the compressed tables and keeps only the selected assessment in memory.
A batch reads the data once. Overview plots read just the two catalogue tables.
[SAIO releases](https://github.com/PaulRegular/saio/releases)

Run the analysis scripts from the tinyAM repository root. The current local
review uses [`saio-2026-12-19-audit`](https://github.com/PaulRegular/saio/releases/tag/saio-2026-12-19-audit) under
`analysis/comp_assessments/results/saio/`. When present, this local copy
takes precedence over the standard download folder. Its manifest gives
the audited fits a separate cache key.

To override the local selection, set `SAIO_DATABASE_DIR` for the current R
session. The following example selects the published November snapshot.

```r
saio_dir <- saio::download_database(
  release = "saio-2026-11-16-curation",
  database_dir = "D:/SAIO/curation"
)
Sys.setenv(SAIO_DATABASE_DIR = saio_dir)
```

You can also pass `database_dir` directly to `read_database()`. Supply
`release` to check that the local copy matches the tag you want to use.

```r
source("analysis/comp_assessments/R/run_assessment.R")
database <- read_database(release = "saio-2026-11-16-curation",
  database_dir = saio_dir)
database$database_release
```

For the historical 28-stock comparison, use
`read_database(revision = "c36cc22df29dc0efb9a96b7e2500caf4bec36c86")`.
This path reads the five tables from the historical SAIO Git commit.
Set `SAIO_REPO` if the checkout is in another location. If its LFS objects
are missing locally, run `git lfs fetch origin <sha>` from the SAIO checkout.
Pass the same `database` to the fitting and overview scripts.

## 2. Fit assessments

For one stock, open `scripts/run_stock.R`, select `translation_tier` and `assessment_id`, and source its Fit section. The literal model call remains in the registered recipe. The workspace exposes its inputs, fit and comparison context. Rerun the Preview line after editing the model; previewing never refits it.

For a batch, open [run_all.R](scripts/run_all.R) and set `translation_tier`, `workers` and `timeout` at the top. The defaults are the curated set, ten workers and 20 minutes per assessment. Use `workers <- 1L` for troubleshooting. The script restores your previous future plan after fitting.

To fit a batch directly in R, choose a plan first.

```r
source("analysis/comp_assessments/R/run_assessment.R")
database <- read_database()
future::plan(future::multisession, workers = 10)
runs <- run_assessments(database = database, tier = "curated",
  cache = TRUE, save_results = TRUE, timeout = 20 * 60)
future::plan(future::sequential)
```

`run_assessments()` uses the caller's plan. The parent session keeps the full SAIO database in memory and sends each worker the data for one assessment at a time. The default `timeout = Inf` allows unrestricted fitting. A finite limit uses a supervised R subprocess so native optimizer code can be stopped. Failed and timed-out attempts remain in the diagnostics.

Each completed assessment is checkpointed immediately when caching is enabled. Checkpoints are replaced only after serialization completes. `cache` saves results; it never skips fitting. Aggregate CSVs are written only with `save_results = TRUE`, after workers finish. Targeted trials must not overwrite the canonical batch summaries.

## 3. Render and inspect dashboards

```r
dashboards <- render_assessment_dashboards(runs)
```

This stage uses returned fits and their original source context. It does not reread SAIO, refit models or calculate OSA residuals. Nonconverged fits with usable predictions may produce clearly identified **troubleshooting** dashboards; they do not become numerically eligible comparisons. Missing fits and render errors remain in `dashboard_manifest.csv`. A rendering failure never loses the saved fit.

Open `results/<tier>/index.html`. Inspect Fisheries/Surveys residuals, Tables → Diagnostics and Model structure before interpreting trends. Rerun dashboard generation independently after fixing a plotting problem. For an edited individual fit, use `view_assessment(fit, assessment)`; explicit mismatches between fit and source revisions remain errors.

## 4. Update the manuscript comparison

The last section of `run_all.R` updates the [tables](results/tables/) and [figures](results/figures/) after a complete curated run. You can also run it on its own from the repository root using saved results. Dashboard rendering is optional.

```r
translation_tier <- "curated"
source("analysis/comp_assessments/scripts/manuscript_comparison.R")
source("analysis/comp_assessments/scripts/stats_plots.R")
source("analysis/comp_assessments/scripts/trend_plots.R")
```

The scripts check coverage and data revisions before replacing the tracked files. Review the updated [Table S1](results/tables/table_s1.csv) and [agreement heatmap](results/figures/agreement_heatmap.png) together. Git retains previous versions. Preliminary plots stay in `results/preliminary/figures/`.

## Retrospectives and hindcasts

The same caller-owned future plan controls package evaluation functions:

```r
future::plan(future::multisession, workers = 10)
retro <- fit_retro(fit, folds = 5)
hind <- fit_hindcast(fit, folds = 5, start_from_fit = TRUE)
print(hind)
vis_tam(hind)
future::plan(future::sequential)
```

By default, the forecast uses observed catch biomass and holds out survey observations and catch composition. Use `proj_settings = list(F_mult = 1)` for a forecast with status-quo fishing mortality.

The printed summary pools forecast errors by age for each survey. Its root mean squared error (RMSE) uses the original survey units. A mean absolute scaled error (MASE) below one indicates smaller errors than carrying the observed index at each age forward by the forecast horizon. The scores include sampled zeros. Compare models in one `fit_hindcast()` call to score them on the same observations. See `hind$scores` for detailed at-age, survey-total, and catch composition scores, `hind$fold_diagnostics` for forecast coverage and failed fits, and `?fit_retro` for score definitions.

## Results and translation guidance

The [19 December audit](snapshots/2026-12-19-manuscript/README.md) describes the 41 translations and the definitions of comparable quantities. The [earlier 29-stock comparison](snapshots/2026-12-18-manuscript/README.md) documents the previous selection.

Generated results remain local and ignored under `results/curated/` and `results/preliminary/`. Fits, checkpoints and dashboards are separated by `cache/<SAIO data key>/<assessment_id>/`. Batch checkpoints share that revision folder. Cached fits record the SAIO release tag and a key from its manifest, or the selected historical SAIO commit, along with the tinyAM revision. Existing historical results keep their original provenance.

The scientific translation instructions remain in [TINYAM_TRANSLATION.md](TINYAM_TRANSLATION.md). Stock-specific assumptions and inherited reviews are in [translation_notes/](translation_notes/README.md); official source evidence is maintained in SAIO. The migration record is in [migration/](migration/README.md). No operational assessment or study hypothesis is changed by this workflow.
