# Assessment scripts

Run these scripts from the tinyAM repository root in RStudio.

The scripts use a compressed release downloaded with `saio::download_database()`.
Set `SAIO_DATABASE_DIR` to use a copy in a custom local folder. Use
`read_database(release = ...)` to check the tag of a local release. Use
`read_database(revision = ...)` and `SAIO_REPO` for historical Git snapshots.
[Analysis workflow](../README.md#1-read-local-saio-data)

1. `run_stock.R` chooses a stock and tier, reads the selected assessment, fits its recipe, and previews the supplied fit independently.
2. `run_all.R` reads the database once, configures the worker count, fits and checkpoints the batch, then renders dashboards and overview figures in separate sections.
3. `observation_readiness.R` audits the supplied `database` or reads the selected SAIO release when run alone.
4. `summary_tables.R` writes [Table S1](../results/tables/table_s1.csv) and the [stock comparison summary](../results/tables/comparison_summary.csv) from a complete curated batch.
5. `stats_plots.R` and `trend_plots.R` rebuild the [heatmap and trend figures](../results/figures/) from the saved comparisons. For preliminary runs they write to `results/preliminary/figures/`.

Set `translation_tier`, `workers` and `timeout` at the top of `run_all.R`. Start with `workers <- 1L` when troubleshooting. The default is 10 workers and a 20-minute deadline per assessment. A finite deadline uses `callr` to stop the fit. Use `timeout <- Inf` to remove the deadline.

`run_all.R` restores your previous future plan after fitting. If you call `run_assessments()` directly, it uses your existing plan. The parent session keeps the SAIO cache and sends each worker one assessment at a time. Use `fit = FALSE` to check the inputs without fitting.

With `cache = TRUE`, each completed attempt is saved immediately under `results/<tier>/cache/<SAIO data key>/<assessment_id>/`, along with the fit when available and stage logs. Interrupted serialization preserves the previous complete checkpoint. `cache` does not reuse or skip fits. Only an intentional full batch should set `save_results = TRUE` to refresh aggregate CSVs.

Run `render_assessment_dashboards(runs)` after fitting. It records rendered, troubleshooting, skipped and failed outcomes in `dashboard_manifest.csv` and rebuilds the tier's index. It never fits or changes numerical eligibility. Troubleshooting dashboards may lack reliable estimates or uncertainty; inspect `check_tam()` and the diagnostic table.

For retrospectives or hindcasts, configure the same future plan and call `fit_retro(fit, folds = 5)` or `fit_hindcast(fit, folds = 5)`, then `vis_tam(result)`. Close workers with `future::plan(future::sequential)` when finished. See the [workflow](../README.md) for catch conditioning and score interpretation.

Git tracks the curated figures and manuscript tables. For consistent PNG text and spacing, install `ragg` for your version of R before plotting. Fits, dashboards and raw batch outputs stay local. [SAIO source curation, extraction and validation](https://github.com/PaulRegular/saio)
