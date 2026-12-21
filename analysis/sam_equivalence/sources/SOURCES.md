# SAM comparison methods and sources

## Reproducing the cod results

The [paper](../../manuscript/tinyAM.qmd) and [Methods S3](../../manuscript/supplement.qmd) use the [four CSVs](../results/) from five specifications. The recorded environment was R 4.4.1 with [stockassessment 0.12.0](https://github.com/fishfollower/SAM/tree/1cc464b80f6f2a4a38b35cce276f13e521761da3/stockassessment). The scripts accept an installed copy of SAM. To select another installation, set `SAM_LIBRARY` to the library directory containing `stockassessment` before loading SAM in a fresh R session. Check `results/sessionInfo.txt` for the version and available Git revision of your run. If you replace the paper's tables, check that the version and source link in the two documents describe that run.

[compare_samjr.R](../compare_samjr.R) runs the [numerical checks](../helpers/check_samjr.R) for each selected model. Open the corresponding entry in `runs` to inspect the fits. The two tinyAM fits answer different questions.

- `fit` starts from SAM estimates. The `optimized_objective` row in [checks.csv](../results/checks.csv) tests this matched fit.
- `default_fit` starts from tinyAM defaults. The dashboard and [default_starts.csv](../results/default_starts.csv) use this independent fit. Both optimizers must converge and the Hessians must be positive definite.

At the SAM estimates and a shared perturbation (SD 0.001), both packages evaluate the joint likelihood, gradient and Hessian without optimizing. We scale derivative differences by one plus the absolute SAM value. A separate refit perturbs the starting values (SD 0.01). Two more refits omit one and two years, respectively. The [abundance pairs](../results/abundance.csv) use the same age and calendar year in each refit. The year in `retro_YYYY_N` is the last year retained. Signed percentage differences are `100 * (tinyAM / SAM - 1)`.

The tolerances in [checks.csv](../results/checks.csv) are `1e-7` for joint objectives, `1e-6` for scaled derivatives, `1e-5` for Laplace objectives and `1e-4` for optimized objectives and scaled summaries. Counts must agree exactly. The four independent-error specifications have 33 checks each. The correlated-error model has two additional missing-age checks.

| Example | Matched assumptions |
|---|---|
| `nscodbiopro` | Use the supplied biology in the baseline fit. The later biology models and stochastic forecasts are outside this comparison. |
| `nscodXtraSd` | Share fishing mortality at ages 5–6. Fit the standard specification and a second model with a multiplicative catch SD for 1993–2005. |
| `codIN3Ben` | Set fishing mortality to zero at ages 1–2 and share it at ages 9–10. SAM includes 115 missing observations as auxiliary states. Their independent densities integrate to one. We subtract their joint contributions and derivatives for common-state comparisons only. The native fit and Laplace likelihood retain those states. |
| `nscodcovar` | Use the upstream spelling `ESTMATED`. The second survey has a shared positive correlation between adjacent ages and separate SDs at ages 1–4. The derivative comparison accounts for SAM's log-distance and tinyAM's logit scales. A missing interior age is checked against a dense Gaussian likelihood. The other three upstream rows require supplied covariance or correlation matrices. |

The dashboards use each model's abundance to weight mean F and M over the same ages. SAM reports arithmetic mean F. The overlays omit intervals for the redefined means and total abundance. Yield is missing when a survey-only year has no native catch weights. These comparisons do not test one-step-ahead residuals or process draws. Likelihood agreement alone cannot establish identifiability.

## Optional printed-output checks

Set `check_printed <- TRUE` in [compare_samjr.R](../compare_samjr.R) to compare ordinary `fit_tam()`, tinyAM with the SAMjr optimizer settings, and native SAM against the original output. All three start from the source's unoptimized `defpar()` values. The SAMjr settings use `nlminb` with 2,000 evaluations and iterations, relative tolerance `1e-10` and three Newton steps. Inspect `results/testmore/` for these checks. Run [test_testmore.R](../helpers/test_testmore.R) to test the supporting code offline.

The [printed-output code](../helpers/samjr_testmore.R) adapts [SAMjr](https://github.com/fishfollower/samjr), revision
`0384774a3f2f8ec3dc3330375998bd73ef6bbe7c`, written by
Anders Nielsen and Christoffer Moesgaard Albertsen.
The adapted file retains the GPL-2 license. The package's license and model implementation are unchanged. The entire analysis
directory is excluded from the tinyAM package build. The GPL-2 terms are
included in [COPYING.SAMJR](COPYING.SAMJR).

All source links below use this revision.

| Source | Use and changes |
|---|---|
| [`testmore/codIN3Ben/script.R`](https://github.com/fishfollower/samjr/blob/0384774a3f2f8ec3dc3330375998bd73ef6bbe7c/testmore/codIN3Ben/script.R) | Original ICES input preparation, configuration and `defpar()` values are evaluated. The fitting call is intercepted, then replaced with the corresponding tinyAM specification. The original objective-only output expression is retained. |
| [`testmore/nscodXtraSd/script.R`](https://github.com/fishfollower/samjr/blob/0384774a3f2f8ec3dc3330375998bd73ef6bbe7c/testmore/nscodXtraSd/script.R) | Same substitution for both Standard and XtraSd models. The original comparison-table output is retained. |
| [`testmore/nscodcovar/script.R`](https://github.com/fishfollower/samjr/blob/0384774a3f2f8ec3dc3330375998bd73ef6bbe7c/testmore/nscodcovar/script.R) | Same substitution through the first, estimated regular AR(1) fit. Compare the three printed numeric fields of the `ESTMATED` row to the upstream output. The other three rows use supplied matrices and are outside the comparison. |
| [`samjr/R/tables.R`](https://github.com/fishfollower/samjr/blob/0384774a3f2f8ec3dc3330375998bd73ef6bbe7c/samjr/R/tables.R), `modeltable.default()` | Adapted table assembly, sorting, likelihood-ratio calculation and column labels. Extraction uses the fitted objective and active outer-parameter count, shared by tinyAM and native SAM. |
| [`samjr/R/fit.R`](https://github.com/fishfollower/samjr/blob/0384774a3f2f8ec3dc3330375998bd73ef6bbe7c/samjr/R/fit.R), `sam.fit()` | A separately labelled protocol run adapts its `nlminb()` settings and three subsequent Newton steps, applied to a fresh tinyAM RTMB objective. Ordinary `fit_tam()` results are also tested, without these additional steps. |
| [`Makefile`](https://github.com/fishfollower/samjr/blob/0384774a3f2f8ec3dc3330375998bd73ef6bbe7c/Makefile), `testmore-%` | Exact generated-output comparison against `res.EXP`, ignoring only trailing carriage returns as in `diff --strip-trailing-cr`. Implemented in R for Windows portability. |

The [input manifest](fixtures.csv) records Git blob identifiers and canonical checksums for the source data, configurations, scripts and expected outputs. Input verification normalizes line endings and trailing blank lines. The scripts use the ICES readers, configuration loader and `defpar()` from `stockassessment`. They do not test the SAMjr readers or copy its likelihood. Agreement at the printed precision can hide smaller numerical differences.

## Northern Shelf haddock (2026)

[compare_haddock.R](../compare_haddock.R) retrieves the [archived SAM fit](https://stockassessment.org/datadisk/stockassessment/userdirs/user3/NShaddock_WGNSSK2026_Run1/run/model.RData) for `NShaddock_WGNSSK2026_Run1` ([assessment chapter](https://ndownloader.figshare.com/files/66104291)). The script checks the file against MD5 `3ae172debf40dbc59d202335d9d08371` before loading it. The local copy is `results/haddock/run_model.RData`.

The comparison covers 1972–2026 and ages 0–8+. Both models integrate first-year abundance without an initial density. They use random-walk recruitment, independent survival innovations with separate SDs for ages 1–7 and 8+, and age-correlated random walks in fishing mortality. They share biological inputs, survey timing, relative precision, 17 baseline catchabilities, three survey powers and 12 observation SD groups. The survey-only year 2026 uses 2025 catch weights to complete tinyAM's grid. We exclude 2026 yield.

- `joint_checks.csv` compares the objective, gradient and full Hessian at the SAM estimates and a shared perturbation.
- `marginal_checks.csv` compares the Laplace objectives at the same fixed parameters and log predictions at the same states and parameters.
- `fit_checks.csv` compares the independent tinyAM fit with the archived assessment. The tolerance for relative differences in fitted series is `1e-5`. At common parameter values it is `1e-7` for stock quantities and `1e-8` for absolute differences in log predictions.

[render_haddock.R](../render_haddock.R) uses ages 2–4 for mean F and 95% Wald intervals where available. SAM reports uncertainty for baseline catchability only. The example has strong correlations among some parameters and age correlation in F close to one. Check the diagnostics before interpreting uncertainty.
