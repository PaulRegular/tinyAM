# Comparing stock assessments with tinyAM

Source data are maintained in the independent **SAIO — Stock Assessment Inputs and Outputs Database**. The comparisons in this folder use the [tinyAM recipes](../../inst/translations/).

## Curated and preliminary translations

[The registry](../../inst/translations/registry.csv) assigns each assessment ID
to one review tier. The 41 curated entries cover the manuscript comparison,
including blocked assessments and unsuccessful fits. The 78 preliminary
entries cover additional assessments. Different years for one stock can
have different IDs and review tiers.

Default batches use curated assessments present in the selected SAIO release.
Set `tier = "preliminary"` in `run_assessments()` for the preliminary batch.
The single-stock runner looks up the tier by ID unless you specify it.
An explicit tier must match the registry.

| `blocked` | Where to find the translation |
|---|---|
| `FALSE` | Packaged recipe and dashboard notes in `inst/translations/<authority>/` |
| `TRUE` | Source limitations in a packaged note or the original readiness script |

The package author (P. Regular) has reviewed the curated entries. Preliminary
translations were developed using OpenAI’s GPT-6 model and await author review.
Review and availability are independent of convergence and agreement with the reference.
To promote a packaged assessment after author review, change its tier
in the registry. The [curated](scripts/curated/) and [preliminary](scripts/preliminary/)
folders retain five and thirteen source checks respectively. The remaining
blocked assessment has a packaged note.

The registry's `source_commit` records the origin of migrated scripts. New
recipes leave it blank. Use Git history and run diagnostics to identify the
model revision. The SAIO data revision is recorded separately.

The [stock notes](translation_notes/) preserve earlier decisions and trials.
The [Georges Bank cod note](../../inst/translations/nefsc/nefsc_cod_georges_bank_2024.md)
describes missing observations. The runner reports `source_readiness_failed`
without preparing a model or inventing inputs for this assessment.

## Packaged assessments

The package and comparison runner share 36 curated and 64 preliminary
recipes. Check which IDs are present in your SAIO release. The runner adds the
dashboard notes and source links. It applies the recipe's optional
`comparison(source, spec)` settings only for official comparisons. Ordinary
`translate_assessment()` and `fit_translation()` calls skip that step.

Examples from the registry follow.

| Stock | Recipe | Main feature |
|---|---|---|
| Northern cod | [DFO 2025](../../inst/translations/dfo/dfo_cod_2j3kl_2025.R) | Reconstructed Smith Sound index and varying natural mortality |
| Scup | [NEFSC 2015](../../inst/translations/nefsc/nefsc_scup_2015.R) | Four catch series and a reconstructed 7+ weight |
| Icelandic haddock | [ICES 2025](../../inst/translations/ices/ices_haddock_iceland_2025.R) | Freely estimated initial abundance |
| North Sea plaice | [ICES 2026](../../inst/translations/ices/ices_plaice_north_sea_2026.R) | Five surveys and shared fishing mortality at ages 9 and 10+ |
| Northeast Atlantic blue whiting | [ICES 2026](../../inst/translations/ices/ices_bluewhiting_northeast_atlantic_2026.R) | Latent initial states and age-correlated observation errors |
| Gulf of Alaska pollock | [AFSC 2024](../../inst/translations/afsc/afsc_pollock_goa_2024.R) | Latent environmental effect on Shelikof catchability |
| Northern Shelf cod | [ICES 2025](../../inst/translations/ices/ices_cod_north_sea_2025.R) | Pooled substocks and abundance-weighted mortality comparisons |
| North Sea Norway pout | [ICES 2026](../../inst/translations/ices/ices_norway_pout_north_sea_2026_benchmark.R) | Annual model with quarterly reference data |
| Icelandic haddock (preliminary) | [ICES 2026](../../inst/translations/ices/ices_haddock_iceland_2026.R) | Spring survey in the final year without catch observations |

After downloading the manuscript release as described in section 1, run
these lines from the tinyAM root.

```r
pkgload::load_all(".", export_all = FALSE)
subset(list_translations(), !blocked)
id <- "dfo_cod_2j3kl_2025"
folder <- "analysis/comp_assessments/results/saio/saio-2026-12-23-digitization"
cod <- translate_assessment(id, database_dir = folder)
cod
cod$index_settings
fit <- fit_translation(cod)
check_tam(fit)

# Compare the fitted historical population with the official assessment.
official <- make_tam_ref(fit, database_dir = folder)
comparison <- compare_estimates(fit, reference = official)
subset(comparison$summary, metric %in% c("ssb", "recruitment", "abundance", "F_bar"))

# Prepare a different model without fitting it.
trial <- update(cod, N_settings = list(process = "iid"))

# Request a preliminary translation explicitly.
haddock <- translate_assessment("ices_haddock_iceland_2026", tier = "preliminary",
                                database_dir = folder)
```

For a direct fit use `fit_translation(id, database_dir = folder)`. A preloaded
SAIO record can also be supplied with `database =`. Northern cod uses
the median official Mbar across the full series. Recheck that calibration
before using this translation for forecasting. Biomass uses January stock
weights and yield uses midyear catch weights.

The package constructs the official reference and aligns estimates for each
comparison. The batch runner passes its prepared source and reviewed settings
to the same constructor used by `make_tam_ref()`. It calls `compare_estimates()`
for the paired series and summaries. The manuscript uses converged fits and
retains matched and approximate comparisons. Inspect `comparison$differences`
for the years, units, definitions and reasons behind each summary. A reference
can be reused with an alternative fit on the same age grid. If the ages change,
build a reference from the new fit.

To omit Smith Sound, pass `smith_sound = FALSE` to `translate_assessment()`.
Both versions start at age 2. See the [Northern cod notes](translation_notes/dfo_cod_2j3kl.md)
for the reasons for this age range and the checks on survey timing.

For southern Gulf cod (2019), `fit_translation()` first fits independent
natural mortality deviations to initialize the random walk. This happens
only at fit time. Supplying `start_par` or changing the mortality process
skips that step. For Western Baltic herring (2026), set `plus_age = 4L`
in `translate_assessment()` to try 4+ instead of the default 5+. With
the manuscript release, the 4+ fit estimated almost no variation in
survival and failed the Hessian check in both implementations. Inspect
`check_tam()` before using that sensitivity. The dashboard test also fits
the limiting case with `N_settings = list(process = "off")`.

The [Northern cod dashboard background](../../inst/translations/dfo/dfo_cod_2j3kl_2025.md)
sits beside the [recipe](../../inst/translations/dfo/dfo_cod_2j3kl_2025.R).
The comparison script adds links from SAIO and identifies sensitivity runs.
For a stand-alone dashboard of the curated fit, supply the same text explicitly.
If you change the model, edit the text to describe your changes.

```r
note <- system.file("translations", "dfo", paste0(id, ".md"),
                    package = "tinyAM", mustWork = TRUE)
vis_tam(fit, background = readLines(note, encoding = "UTF-8"))
```

The [review notes](translation_notes/dfo_cod_2j3kl.md) document source
decisions and earlier trials. [manuscript.csv](translation_notes/manuscript.csv)
supplies the short summaries in Table S1.

### Check the migration

The 36 curated models and the initial preliminary Icelandic haddock recipe
have reference fits from tinyAM commit `34a23514` and the December 23
digitization release. To rebuild them, open that commit in a
separate checkout. In a fresh R session there, set `current` to the absolute
path of the checkout you are testing. Then run the following code.

```r
pkgload::load_all(".", export_all = FALSE)
source("analysis/comp_assessments/R/run_assessment.R")
source("analysis/comp_assessments/tests/helper_stock.R")
entries <- read.csv(file.path(current, "inst/translations/registry.csv"))
entries <- subset(entries, !blocked &
  (tier == "curated" | assessment_id == "ices_haddock_iceland_2026"))
folder <- file.path(current, "analysis/comp_assessments/results/translation-reference")
dir.create(folder, recursive = TRUE, showWarnings = FALSE)
db <- read_database(release = "saio-2026-12-23-digitization")
for (i in seq_len(nrow(entries))) {
  id <- entries$assessment_id[i]
  record <- read_assessment(id, db)
  ref <- .assessment_worker(record, getwd(), fit = TRUE, timeout = 1200,
                            tier = entries$tier[i])
  if (id == "afsc_pop_bsai_2024" && ref$diagnostics$status == "timed_out") {
    saveRDS(.test_stock(record)$dat, file.path(folder, paste0(id, "-prepared.rds")))
    next
  }
  stopifnot(ref$diagnostics$status %in% c("converged", "not_converged"))
  saveRDS(ref$fit, file.path(folder, paste0(id, ".rds")))
}
```

Return to the current checkout and start a fresh R session.
Run `source("analysis/comp_assessments/tests/test_package_translations.R")`
to refit these assessments through the comparison workflow and check the input
tables, model settings, predictions, parameters and uncertainty against
the independent fits. The check preserves Alaska plaice's nonconvergence
and compares its objective and parameters without interpreting uncertainty.
If Pacific ocean perch times out at 20 minutes, the check compares the
prepared inputs only. A completed reference fit takes precedence over
the prepared inputs. The check leaves manuscript results untouched.

To check the comparison calculations without refitting, use those same
archived fits in a fresh R session and run
`source("analysis/comp_assessments/tests/test_paper_comparisons.R")`.
This reads the official references with `make_tam_ref()` and compares every
summary column returned by `compare_estimates()` with the manuscript table.
The original 34 converged assessments contribute 136 cells, including the
unavailable and non-equivalent quantities.

The Northern cod test compares the fitted states and their uncertainty
with the archived fit. Catch weights affect yield and production, so
the test checks those quantities separately using the published midyear
weights and fitted catch numbers.

Inspect diagnostics as well as agreement. Northern cod has residual
advisories. Blue whiting, Northern Shelf cod and Norway pout have high
correlations of fishing mortality increments across ages. Northern Shelf
cod used the standard retry with zero starting log catchability coefficients.

### Preliminary migration

The other 63 preliminary recipes were checked against the scripts at
`9b565221` with the same December 23 release. The runner used
`run_assessment(id, database, tier = "preliminary")` in each checkout.
Prepared inputs, settings and comparison definitions agreed in all 63
cases. For the 59 returned fits, the objective, fitted values, reported
uncertainty and comparisons matched at zero tolerance. The comparison
excluded run time, code revision and R session environments.

| Outcome in both checkouts | Count | Cases to review |
|---|---:|---|
| Converged | 53 | Check diagnostics and agreement with official estimates before use. |
| Did not converge | 6 | DFO 3Ps cod, southern Gulf fall herring and winter flounder, NAFO 3LNO American plaice, NEFSC pollock and NOAA Acadian redfish. |
| Fit failed | 3 | DFO northern mackerel returned a row replacement error. ICES Faroe ling and sandeel Area 4 had non-finite gradients. |
| Synthetic inputs only | 1 | Southern Argentine hake is absent from this release. Repeat with real inputs when available. |

Run `source("analysis/comp_assessments/tests/test_stock_scripts.R")` to
check the comparison workflow against the public translation for each
available preliminary recipe present in your release. This check prepares
the models without fitting. The [Argentine hake test](tests/test_argentina_merluccius_hubbsi_south_41s_2025.R)
checks the recipe on synthetic observations.

## 1. Read local SAIO data

Run these commands from the tinyAM repository root in RStudio. Install SAIO
once, then download the [digitization release](https://github.com/PaulRegular/saio/releases/tag/saio-2026-12-23-digitization)
used for the manuscript. SAIO verifies the files and reuses an intact copy.

```r
install.packages("pak")
pak::pak("PaulRegular/saio")

tag <- "saio-2026-12-23-digitization"
saio::download_database(
  release = tag,
  database_dir = file.path("analysis", "comp_assessments", "results", "saio", tag)
)
```

Both tiers can now run offline. To inspect one assessment before fitting, use

```r
source("analysis/comp_assessments/R/run_assessment.R")
plaice <- read_database(assessment_id = "dfo_american_plaice_4t_2016")
plaice$database_release
```

A single-stock run scans the compressed tables and keeps the selected rows in
memory. A batch reads all five tables once. Plots need only the two catalogues
and saved results. The scripts look for the manuscript release in the folder
above, then in SAIO's standard download folder. To select another copy, use
`Sys.setenv(SAIO_DATABASE_DIR = "D:/SAIO/data")` or pass `database_dir` to
`read_database()`. Supply `release` to check a specific tag.

SAIO identifies values read from graphs with `source_type = "digitized"`.
Check `notes` to see which fields were digitized. A dagger marks comparisons
that use a digitized point estimate. It does not apply when only the
uncertainty limits came from a graph.

The saved fits predate publication. All five tables were checked for the
41 curated assessments and their rows were identical to the published data.
[Table S1](results/tables/table_s1.csv) records the published release and
retains the original fit identifiers in `fit_database_ref` and `fit_database_key`.
This check applies only to that curated batch.

For the historical 28-stock comparison, use
`read_database(revision = "c36cc22df29dc0efb9a96b7e2500caf4bec36c86")`.
This path reads the five tables from the historical SAIO Git commit.
Set `SAIO_REPO` if the checkout is in another location. If its LFS objects
are missing locally, run `git lfs fetch origin <sha>` from the SAIO checkout.
Pass the same `database` to the fitting and overview scripts.

## 2. Fit assessments

For one stock, open `scripts/run_stock.R`, select `translation_tier` and
`assessment_id`, and source its Fit section. The workspace exposes its inputs,
fit and comparison context. Packaged stocks also expose the editable
translation as `spec`. Rerun the Preview line after editing and fitting a
model. Previewing never refits it.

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
source("analysis/comp_assessments/scripts/summary_tables.R")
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
