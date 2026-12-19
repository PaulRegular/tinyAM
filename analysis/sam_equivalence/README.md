# SAM likelihood equivalence checks

These tests compare tinyAM with native [SAM](https://github.com/fishfollower/SAM) using pinned SAMjr examples and the 2026 Northern Shelf haddock assessment. The [manuscript](../manuscript/tinyAM.qmd) uses the five SAMjr specifications. The haddock assessment is a separate application.

## Start here in RStudio

From the tinyAM project root, open [review_samjr.R](review_samjr.R). Run it by numbered section or source it in one go. You only need the saved CSVs, `ggplot2`, `scales` and `testthat`. The script prints the comparisons and tests each claim. It leaves the data and plots in your workspace.

```r
source("analysis/sam_equivalence/review_samjr.R")
overview       # Largest differences by model
comparison     # Which model sets each bound in the text?
age_map        # Signed differences in abundance by age, year and refit
peak           # The exact pair behind the largest percentage
View(detail)   # Both estimates for every year at the selected age
```

![Largest differences between tinyAM and SAM for each of the five cod models](manuscript/overview.png)

| Manuscript comparison | Open the values | What to look for |
|---|---|---|
| Joint negative log-likelihood | [10 paired evaluations](manuscript/joint.csv) | `joint_1` uses the SAM estimates. `joint_2` perturbs the shared parameters and states once (SD 0.001). Neither step optimizes. |
| Gradients and Hessians | [167 numerical checks](manuscript/checks.csv) | Filter on `gradient_1`, `gradient_2`, `hessian_1` and `hessian_2`. The last digit identifies the same two points. |
| Maximized marginal log-likelihood | [Five independent fits](manuscript/default_starts.csv) | Compare the two optimized negative log-likelihoods. Reversing the signs leaves the absolute difference unchanged. The `optimized_objective` rows in the 167 checks use SAM starts and answer a different question. |
| Abundance at age | [Paired estimates](manuscript/abundance.csv) and [age-by-year plot](manuscript/abundance.png) | Each model has a refit from perturbed starts (SD 0.01) and two retrospective refits. The year in `retro_YYYY_N` is the last year retained. |

For example, the largest relative difference comes from the fit of `codIN3Ben` with perturbed starts. Run section 4 and look at `peak`. For age 1 in 1980, the estimates are 49,576.789 (SAM) and 49,578.404 (tinyAM), in thousands of fish. The signed difference is `100 * (tinyAM / SAM - 1)`, or +0.003257%. Section 8 [overlays the two series](manuscript/series.png). Change `model_id` and `age_id` there to examine any other row of the plot.

## Walk through one fit or rebuild all five

For live fits start a fresh R 4.4 session with the pinned SAM installation described [below](#native-sam-likelihood-comparisons). Different SAM revisions share the same version number. If necessary, set `Sys.setenv(SAM_LIBRARY = "path/to/SAM-library")` before loading `stockassessment`. The first run downloads any missing SAMjr inputs.

1. In [check_samjr.R](check_samjr.R), choose `case` and, for `nscodXtraSd`, `variant`. Run the sections in order. Inspect `joint`, `g` and `h` after section 4, `fit` after section 5, then `fitted_tiny`, `fitted_native`, `retro` and `trials`. The SAM optimizer output is available in `sam_trace`, `perturbed_trace` and `retro_trace`.
2. To run the whole set, source [compare_samjr.R](compare_samjr.R) with `selection <- "all"`. The batch runner uses the same sections for each model and saves individual fits in `results/samjr/`.
3. Source [collect_samjr.R](collect_samjr.R) to fit each model from tinyAM defaults and extract the four CSVs. Older saved comparisons without paired joint likelihoods need to be rebuilt in step 2. The new tables go to `results/review/`. Select that folder in section 1 of [review_samjr.R](review_samjr.R) to compare a new run with the manuscript bounds. The saved manuscript inputs stay separate.

The three bounds describe the R 4.4.1 results. A new optimizer or platform can change the last digits and exceed a reported maximum while still passing the numerical tests. Use the CSVs in R to retain the precision of the paired values.

## Comparison protocols

| Question | Script | Starting values for tinyAM |
|---|---|---|
| Can tinyAM recover the archived haddock estimates? | [compare_haddock.R](compare_haddock.R) | tinyAM defaults |
| Can tinyAM reproduce the SAMjr reference output? | [samjr_testmore.R](samjr_testmore.R) | Unoptimized SAM defaults from `defpar()` |
| Do both implementations give the same likelihoods, derivatives and estimates? | [check_samjr.R](check_samjr.R) | Fitted SAM estimates for the matched refits, perturbed estimates for additional refits and full-data fits for retrospective peels |

The likelihood checks evaluate both implementations at the same parameter and state values, including a point away from the fitted solution. A separate [starting-value check](#checking-samjr-examples-from-tinyam-defaults) shows how to try the SAMjr examples from tinyAM defaults.

## SAMjr printed-output tests

```sh
Rscript analysis/sam_equivalence/compare_samjr.R SAM-library testmore
Rscript analysis/sam_equivalence/test_testmore.R
```

Using unchanged SAMjr inputs and expected outputs (revision `0384774a3f2f8ec3dc3330375998bd73ef6bbe7c`), all three implementations reproduce both scripts' printed results exactly:

| Script | Matched output |
|---|---|
| `codIN3Ben` | Objective `751.6052` |
| `nscodXtraSd` | Log-likelihood, parameter count, AIC and LR test (*p* = `0.3031836`) |

Implementations are ordinary `fit_tam()`, tinyAM's likelihood with SAMjr optimizer controls, and native SAM (**six passing comparisons**). Each starts from the source's **unoptimized `defpar()` values**, not a fitted SAM solution. The protocol optimizer uses `nlminb` (`eval.max = iter.max = 2000`, `rel.tol = 1e-10`) and three Newton steps for every fit. All fits pass convergence/Hessian checks. No scientific settings were tuned.

The runner verifies fixture hashes and exact printed output (ignoring trailing carriage returns only), saves fits/checks/warnings under ignored `results/testmore/`, and exits nonzero on failure. This is **printed-output equivalence**, not bitwise identity. Harness tests pass on R 4.4.1 and 4.6.1; the complete comparison was rerun on R 4.4.1.

`testmore` also checks the estimated-correlation row described below.

`samjr_testmore.R` adapts attributed GPL-2 source workflows; [SOURCES.md](SOURCES.md) documents changes. The likelihood is implemented by tinyAM; native SAM provides input/configuration utilities. SAMjr readers are not tested. The full `nscodbiopro` output script is excluded because its later biology processes and stochastic forecasts are unsupported here.

## Estimated observation correlation

```sh
Rscript analysis/sam_equivalence/compare_samjr.R SAM-library covariance
```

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

Run from the repository root with R 4.4 and the pinned SAM library:

```sh
Rscript analysis/sam_equivalence/compare_samjr.R SAM-library all
```

Use `baseline` for `nscodbiopro`'s supplied-biology `fit0`. The `all` option includes the printed-output and covariance tests. Sources are pinned to SAMjr `0384774a3f2f8ec3dc3330375998bd73ef6bbe7c` and SAM `1cc464b80f6f2a4a38b35cce276f13e521761da3` (stockassessment 0.12.0). `fixtures.csv` records provenance and hashes. Results and failures are retained under ignored `results/`.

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

Render a saved comparison without refitting:

```sh
Rscript analysis/sam_equivalence/render_samjr.R analysis/sam_equivalence/results/samjr/nscodXtraSd/extra_sd.rds
```

OSA residual and process-draw equivalence remain untested. An exploratory, non-fixture configuration estimated catch SD near `4e-5` and failed positive-definite uncertainty checks despite matching objectives. **Likelihood equivalence does not establish identifiability**; AIC/cAIC normalization cautions still apply.

## Checking SAMjr examples from tinyAM defaults

After running `compare_samjr.R` with `all`, use the saved inputs to fit a specification independently. For example, run these lines from the repository root.

```r
pkgload::load_all(".")
x <- readRDS("analysis/sam_equivalence/results/samjr/nscodXtraSd/extra_sd.rds")
s <- x$input
fit <- do.call(fit_tam, c(list(data = s$obs, years = s$years, ages = s$ages), s$settings))
check_tam(fit)
fit$opt$objective - x$native$opt$objective
```

On R 4.4.1, all five specifications converged from tinyAM defaults with positive-definite Hessians. The optimized objectives differed from native SAM by less than `1.7e-8`. The supplied-biology baseline in `nscodbiopro` previously encountered a non-finite gradient with all log catchabilities initialized to zero. It converges when `make_par()` initializes each survey's scale from matched index and catch observations. This additional check is separate from the 167 numerical comparisons.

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

