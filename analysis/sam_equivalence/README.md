# SAM likelihood equivalence checks

The [manuscript](../manuscript/tinyAM.qmd) compares tinyAM with [SAM](https://github.com/fishfollower/SAM) using five model specifications from four SAMjr cod examples. The [Northern Shelf haddock comparison](#northern-shelf-haddock-2026) is a separate application.

## Start here in RStudio

From the tinyAM project root, choose **one** script. Both fitting scripts use your installed `stockassessment` and download any missing example inputs.

| Goal | Script |
|---|---|
| Step through one model | [check_samjr.R](check_samjr.R) fits the model and prints the numerical checks. |
| Run all five models | [compare_samjr.R](compare_samjr.R) runs the checks, refits from tinyAM defaults and saves the four review tables. |
| Inspect saved results without fitting | [plot_samjr.R](plot_samjr.R) plots the [manuscript results](#review-the-saved-results) or [your new results](#rebuild-all-five-comparisons). |

```r
source("analysis/sam_equivalence/check_samjr.R")
```

For one model, choose `case` in section 1 of `check_samjr.R` and run sections 1–10 in order. The default example (`nscodcovar`) has survey errors correlated across ages. For `nscodXtraSd`, also choose `variant` (`"standard"` or `"extra_sd"`). Inspect `result$checks` for differences and tolerances and `result$abundance` for paired estimates by age and year.

### Review the saved results

You need only `ggplot2`, `scales` and `testthat`. Stop after section 8 to inspect the results in RStudio. Sourcing the whole script also runs **section 9, which writes three PNGs** to the selected folder and replaces any existing copies.

```r
overview       # Largest differences by model
comparison     # Which model gave each maximum, before and after rounding?
age_map        # Signed differences in abundance by age, year and refit
peak           # The exact pair behind the largest percentage
series         # SAM and tinyAM estimates for the selected model and age
View(detail)   # Both estimates for every year at the selected age
```

Section 5 checks the maxima against the [manuscript calculations](../manuscript/sam-results.R) before rounding. The largest absolute differences were `2.3e-12` for joint negative log-likelihood and `1.7e-8` for marginal negative log-likelihood from tinyAM defaults. Across 15 paired refits, the largest absolute percentage difference in abundance at age relative to SAM was `0.0033%`. The manuscript and overview round all three maxima to two significant figures.

### Rebuild all five comparisons

Leave `selection <- "all"` in `compare_samjr.R`. It uses the same SAM fits for the printed-output and numerical checks. It runs `check_samjr.R` for each model, saves the comparisons in `results/samjr/` and independently refits all five models from tinyAM defaults.

```r
source("analysis/sam_equivalence/compare_samjr.R")
```

Only a successful full run writes `checks.csv`, `joint.csv`, `default_starts.csv` and `abundance.csv` to `results/review/`. Partial runs leave the previous review tables in place.

**By default, `plot_samjr.R` still reads `manuscript/`.** To review the new fits, run the commented line in section 1 after the default `folder` assignment and before reading the CSVs.

```r
folder <- file.path(root, "results", "review")
```

Continue through sections 2–8. The overview and `comparison` now show the maxima for your run. Results on another platform or with a different optimizer may differ slightly from the saved R 4.4.1 results and still pass the numerical tests. The test tolerances are in `checks$tolerance`.

### Other scripts

| Script | Role |
|---|---|
| [samjr_helpers.R](samjr_helpers.R) | Loaded automatically. Reports the installed SAM version, verifies inputs, translates model settings and parameters, and runs the single-model checks for each batch fit. |
| [samjr_testmore.R](samjr_testmore.R) | Loaded automatically. Reads the SAMjr examples and compares printed output from tinyAM and SAM with the reference output. |
| [test_testmore.R](test_testmore.R) | Tests the comparison code without fitting models or downloading data. |
| [render_samjr.R](render_samjr.R) | Builds an HTML dashboard from one saved comparison in `results/samjr/` without refitting. |
| [compare_haddock.R](compare_haddock.R) | Fits tinyAM from its defaults and compares it with the archived 2026 haddock assessment. |
| [render_haddock.R](render_haddock.R) | Builds the haddock dashboard from the saved comparison. |

## Reading the manuscript results

![Largest differences between tinyAM and SAM for each of the five cod models](manuscript/overview.png)

| Manuscript comparison | Open the values | What to look for |
|---|---|---|
| Joint negative log-likelihood | [10 paired evaluations](manuscript/joint.csv) | `joint_1` uses the SAM estimates. `joint_2` perturbs the shared parameters and states once (SD 0.001). Neither step optimizes. |
| Gradients and Hessians | [167 numerical checks](manuscript/checks.csv) | Filter on `gradient_1`, `gradient_2`, `hessian_1` and `hessian_2`. The last digit identifies the same two points. |
| Maximized marginal log-likelihood | [Five independent fits](manuscript/default_starts.csv) | Compare the two optimized negative log-likelihoods. Reversing the signs leaves the absolute difference unchanged. The `optimized_objective` rows in the 167 checks use SAM starts and answer a different question. |
| Abundance at age | [Paired estimates](manuscript/abundance.csv) and [age-by-year plot](manuscript/abundance.png) | Each model has a refit from perturbed starts (SD 0.01) and two retrospective refits. The year in `retro_YYYY_N` is the last year retained. |

For example, the largest relative difference comes from the fit of `codIN3Ben` with perturbed starts. Run section 4 and look at `peak`. For age 1 in 1980, the estimates are 49,576.789 (SAM) and 49,578.404 (tinyAM), in thousands of fish. The signed difference is `100 * (tinyAM / SAM - 1)`, or +0.003257%. Section 8 [overlays the two series](manuscript/series.png). Change `model_id` and `age_id` there to examine any other row of the plot.

## SAMjr printed-output tests

To run only the printed-output comparisons, set `selection <- "testmore"` in section 1 of `compare_samjr.R`. To test the comparison code itself without fitting or downloading data, run this command from the repository root.

```sh
Rscript analysis/sam_equivalence/test_testmore.R
```

All three implementations reproduce the printed results of both scripts using the unchanged SAMjr inputs and expected outputs from revision `0384774a3f2f8ec3dc3330375998bd73ef6bbe7c`.

| Script | Matched output |
|---|---|
| `codIN3Ben` | Objective `751.6052` |
| `nscodXtraSd` | Log-likelihood, parameter count, AIC and LR test (*p* = `0.3031836`) |

Implementations are ordinary `fit_tam()`, tinyAM's likelihood with SAMjr optimizer controls, and native SAM (**six passing comparisons**). Each starts from the source's **unoptimized `defpar()` values**, not a fitted SAM solution. The protocol optimizer uses `nlminb` (`eval.max = iter.max = 2000`, `rel.tol = 1e-10`) and three Newton steps for every fit. All fits pass convergence/Hessian checks. No scientific settings were tuned.

The runner verifies input hashes and compares printed output, ignoring trailing carriage returns. It saves fits, checks and warnings in `results/testmore/` and exits with an error on failure. Agreement at the printed precision can hide small numerical differences. The runner tests passed on R 4.4.1 and 4.6.1. The complete comparison used R 4.4.1.

`testmore` also checks the estimated-correlation row described below.

`samjr_testmore.R` adapts attributed GPL-2 source workflows; [SOURCES.md](SOURCES.md) documents changes. The likelihood is implemented by tinyAM; native SAM provides input/configuration utilities. SAMjr readers are not tested. The full `nscodbiopro` output script is excluded because its later biology processes and stochastic forecasts are unsupported here.

## Estimated observation correlation

Set `selection <- "covariance"` in section 1 of `compare_samjr.R` to run the printed-output and numerical checks for `nscodcovar` alone.

The `ESTMATED` row of `nscodcovar` uses a shared positive adjacent-age
correlation for the second survey, with separate marginal SDs at ages 1–4.
Catch and the first survey retain independent errors. Ordinary `fit_tam()`,
the SAMjr optimization protocol and native SAM reproduce the pinned row's
log-likelihood `-276.9702`, 18 fixed parameters and AIC `589.9404` from the
source starts. The fitted adjacent-age correlation is about 0.289. The
other three rows use supplied correlation or covariance matrices and are
outside this comparison.

The numerical comparison also covers matched and perturbed joint objectives,
gradients and Hessians, the Laplace objective, fitted quantities, uncertainty,
perturbed starts and retrospective peels. The derivative comparison accounts
for SAM's log-distance parameter and tinyAM's logit correlation. The source
fit has no missing observations. A separate likelihood check removes an
interior survey age and compares tinyAM with a dense Gaussian likelihood
using the observed covariance submatrix at two parameter vectors. The
largest difference is `5.69e-14`.

## Native SAM likelihood comparisons

The command-line equivalent of sourcing `compare_samjr.R` runs all five models with your installed SAM.

```sh
Rscript analysis/sam_equivalence/compare_samjr.R
```

The default `all` includes the printed-output and covariance tests. Use `baseline` for the supplied-biology fit in `nscodbiopro`. The batch saves the R session, SAM version and Git revision (when available) in `results/sessionInfo.txt`. All runs check the same SAMjr inputs against [fixtures.csv](fixtures.csv).

### Reproduce the manuscript environment

The saved results used R 4.4.1, `stockassessment` 0.12.0 ([SAM revision 1cc464b8](https://github.com/fishfollower/SAM/tree/1cc464b80f6f2a4a38b35cce276f13e521761da3/stockassessment)) and [SAMjr examples 0384774a](https://github.com/fishfollower/samjr/tree/0384774a3f2f8ec3dc3330375998bd73ef6bbe7c/testmore). To use a separate copy of SAM, start a fresh session and point `SAM_LIBRARY` at the directory containing `stockassessment` before running either script.

```r
Sys.setenv(SAM_LIBRARY = "path/to/SAM-library")
```

### Numerical checks

**All five specifications pass 167 numerical checks on R 4.4.1.** The four independent-observation specifications have 33 checks each and the correlated specification has 35. The comparisons cover objectives, derivatives, Laplace likelihoods, parameter estimates and SEs, N/F, predictions, AIC and aligned stock summaries. Both packages pass a 0.01-SD perturbed-start fit and two retrospective peels per specification.

| Specification | Max. joint objective difference | Optimized difference (SAM starts) | Max. scaled SE difference |
|---|---:|---:|---:|
| `nscodbiopro` supplied biology | 4.55e-13 | 2.27e-12 | 7.43e-12 |
| `nscodXtraSd` standard | 3.41e-13 | 1.14e-13 | 5.41e-12 |
| `nscodXtraSd` extra SD | 4.55e-13 | 3.41e-13 | 6.43e-12 |
| `codIN3Ben` unfished young ages | 2.27e-12 | 3.07e-12 | 7.56e-10 |
| `nscodcovar` estimated survey AR(1) | 1.14e-13 | 3.41e-13 | 8.45e-8 |

Tolerance limits are `1e-7` for joint objectives, `1e-6` for scaled derivatives, `1e-5` for Laplace objectives and `1e-4` for optimized objectives and scaled summaries. Scaled differences divide by `1 + abs(native value)`. Relative N differences use native N. State and observation counts must match exactly. The largest observed scaled derivative and Laplace differences are `2.71e-12` and `3.07e-12`, respectively. The maximum relative N difference across perturbed and peel fits is `3.26e-5`.

Model-specific handling is unchanged: `nscodXtraSd` binds F at ages 5–6 and estimates a multiplicative 1993–2005 catch SD using `catch_settings$sd_form`; `codIN3Ben` fixes F to zero at ages 1–2 and shares F at ages 9–10. The latter has 115 missing observations represented as auxiliary Gaussian states in SAM. Their independent densities integrate to one and are subtracted, with derivatives, only for common-state joint comparisons. The original native fit and full Laplace objective remain intact; random-state counts differ by 115. Survey-only years may require padded catch weights; their yield is not compared. Fbar is aligned using tinyAM's abundance-weighted definition, not SAM's arithmetic Fbar intervals.

Use [render_samjr.R](render_samjr.R) to build a dashboard from a saved comparison without refitting.

```sh
Rscript analysis/sam_equivalence/render_samjr.R analysis/sam_equivalence/results/samjr/nscodXtraSd/extra_sd.rds
```

OSA residual and process-draw equivalence remain untested. An exploratory, non-fixture configuration estimated catch SD near `4e-5` and failed positive-definite uncertainty checks despite matching objectives. **Likelihood equivalence does not establish identifiability**; AIC/cAIC normalization cautions still apply.

## Checking SAMjr examples from tinyAM defaults

Section 4 of `compare_samjr.R` fits all five specifications from tinyAM defaults. To repeat just one of these fits, use its saved inputs.

```r
pkgload::load_all(".")
x <- readRDS("analysis/sam_equivalence/results/samjr/nscodXtraSd/extra_sd.rds")
s <- x$input
fit <- do.call(fit_tam, c(list(data = s$obs, years = s$years, ages = s$ages), s$settings))
check_tam(fit)
fit$opt$objective - x$native$opt$objective
```

On R 4.4.1, all five specifications converged from tinyAM defaults with positive-definite Hessians. The largest absolute difference in optimized objectives relative to native SAM was `1.7e-8` (rounded). The supplied-biology baseline in `nscodbiopro` previously encountered a non-finite gradient with all log catchabilities initialized to zero. It converges when `make_par()` initializes each survey's scale from matched index and catch observations. This additional check is separate from the 167 numerical comparisons.

## Northern Shelf haddock (2026)

The script fits the official `NShaddock_WGNSSK2026_Run1` specification (1972–2026, ages 0–8+) with **tinyAM's default starting values**. It uses the archived data and configuration to fit the model before reading any fitted parameters. Run from the repository root with R 4.4 and pinned SAM `1cc464b80f6f2a4a38b35cce276f13e521761da3`.

```sh
Rscript analysis/sam_equivalence/compare_haddock.R path/to/run_model.RData path/to/SAM-library
Rscript analysis/sam_equivalence/render_haddock.R
```

The script checks the source input MD5 (`3ae172debf40dbc59d202335d9d08371`). Results, warnings and dashboards are saved under ignored `results/haddock/`. Rerun the comparison before rendering if your saved fit used SAM starting values.

- `joint_checks.csv` compares the joint negative log-likelihood, gradient and full Hessian at the SAM estimates and a common perturbation (SD 0.001). The perturbation is an evaluation point only.
- `marginal_checks.csv` compares the Laplace objectives at the same fixed parameters and the log predictions at the same states and parameters.
- `fit_checks.csv` compares the independently optimized tinyAM fit with the archived SAM assessment. The dashboard overlays these fits. The relative tolerance for the fitted series is `1e-5` (0.001%) to allow for optimizer stopping error. At identical states and parameters the tolerances are `1e-7` for relative differences in stock quantities and `1e-8` for absolute differences in log predictions.

Both implementations integrate first-year N without an initial density, use random-walk recruitment, independent survival innovations (one SD for ages 1–7, another for 8+), and age-correlated F random walks with one state per age. They retain the same M, maturity, weights, survey timing, zero spawning fractions and relative precision, including 17 baseline catchability coefficients, three positive survey powers and 12 observation-SD groups. The F-correlation transformations are equivalent; no source estimates are fixed as parameter constraints. The source's 2026 survey-only year lacks catch weights: 2025 weights are repeated for tinyAM's input grid, but **2026 yield is excluded**.

| Measure | Difference or value |
|---|---:|
| Observations / fixed parameters / N-F states | 1,153 / 37 / 990 |
| Maximum joint-objective difference at common values | 1.14e-12 |
| Maximum gradient / full-Hessian difference at common values | 5.85e-12 / 1.16e-10 |
| Laplace objective at the SAM estimates (both models) | 650.04377631258 |
| Optimized-objective difference (tinyAM minus SAM) | 5.84e-9 |
| Maximum absolute fixed-parameter difference on the optimizer scale | 8.39e-6 |
| Maximum relative differences in fitted N / F at age | 3.52e-6 / 3.42e-6 |

The tinyAM fit converged (optimizer code 0, maximum absolute gradient `0.00291` against a tolerance of `0.01`) with a positive-definite Hessian. The joint Hessian comparison includes the random-state block and cross derivatives. The F correlation approaches a boundary, three parameter pairs are highly correlated, and some residuals are large or serially correlated. **Numerical agreement does not validate model assumptions.**

The dashboard uses the assessment's F range (ages 2–4) and weights each fit by its own abundance at age. SAM reports an arithmetic mean over those ages. The dashboard uses 95% Wald intervals for both fits. Only compare state SEs that account for the same sources of uncertainty.

Sources: [assessment chapter](https://ndownloader.figshare.com/files/66104291), [official SAM run](https://stockassessment.org/datadisk/stockassessment/userdirs/user259/NShaddock_WGNSSK2026_Run1/), [pinned SAM code](https://github.com/fishfollower/SAM/tree/1cc464b80f6f2a4a38b35cce276f13e521761da3/stockassessment).

