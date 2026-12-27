# NAFO translation readiness and fits

The original review used the local SAIO snapshot at commit `eee9dd7e2d683041e8f25d1d28e2db8d483c22b1`. Source tables and reviews remain in SAIO. The three fit candidate recipes use ages and inputs retained in the source tables; a fourth preliminary recipe records a source blocker. No age data were digitized from plots or inferred from fitted outputs.

| Assessment record | Readiness and fitted grid | Main limitation |
|---|---|---|
| `nafo_cod_3m_2026` | Ready for a limited fit, 1988–2025, ages 2–8+ | Age 1 is omitted; source zeros are omitted as specified; the incomplete 2018 age-8+ survey value is excluded. Source-estimated M is represented by fixed prior medians. |
| `nafo_cod_3no_2021` | Inputs support an approximate ADAPT translation, 1960–2019, ages 3–12 | Age 2 is omitted because stock weights begin at age 3. Source catch is exact and survey residuals have equal log-scale weights; tinyAM uses a tight finite catch SD and unit index SD. Age-12 F constraints are not reproduced. |
| `nafo_american_plaice_3lno_2021` | Inputs support an exploratory translation, 1960–2020, ages 5–15+ | The 2026 record is monitoring only. For the historical 2021 run, compare digitized SSB, recruitment and abundance at ages 5+. Terminal survivors cannot substitute for historical numbers at age. The source warns that absolute estimates are unreliable. |
| `nafo_redfish_3m_2024` | Explicitly blocked before fitting | The detailed 2024 assessment report is inaccessible; the available sources provide catch totals, projections and five digitized historical trajectories for 1989–2023. Age-specific catch, survey indices, weights and maturity remain unavailable. |

All three fit candidate grids passed the input checks without fitting after the final settings were applied. The [redfish note](../../../inst/translations/nafo/nafo_redfish_3m_2024.md) records the missing inputs. Catch and index observation SDs are supplied as fixed values, so the fit recipes use `sd_form = ~0`.

## Curated Flemish Cap cod

The curated 2026 recipe uses ages 1–8+ with structural-zero fishing mortality at age 1 and a shared F state at ages 7–8+. The EU survey's age-1 abundance exponent is estimated with `q_power()`. Other ages retain proportional catchability. The translation represents the survey interval by its midpoint, retains the baseline 2018 survey omission and fixes M at the source prior medians. It approximates the source fleet mortality process and omits the Bayesian priors.

The curated recipe now uses the default starting values in `tinyAM`. On the 19 December 2026 SAIO release, the age-1 fit converged with a positive definite Hessian and a maximum absolute gradient of 0.00145. The objective agreed to three decimal places with the previous fit initialized from official N and F estimates.

The historical comparison below used SAIO `cecb45ad` and covered 1988–2025. At the time, the age-1 fit exceeded the gradient tolerance with default starts, so we initialized it from official N and F estimates. The age-2 baseline passed from default starts.

| Metric | Baseline median absolute difference | Curated median absolute difference | Curated terminal difference | Curated trend correlation |
|---|---:|---:|---:|---:|
| SSB | 15.3% | 13.3% | +12.0% | 0.995 |
| Recruitment | 21.9% | 10.3% | +6.9% | 0.983 |
| Abundance | 12.6% | 11.3% | +7.6% | 0.986 |
| Fbar | 18.0% | 13.1% | −17.6% | 0.889 |

The curated recruitment comparison uses age 1, while the baseline uses age 2 as a proxy. SSB and abundance use all modeled ages in each fit, with both reference and tinyAM series aligned to the same ages within each comparison. Fbar remains approximate because the official average is unweighted.

## Historical 3M cod fit and comparison

The final fit used package-default starting values and converged. The supplied-SD formulas were changed from `~1` to `~0` so the supplied values are not accompanied by an additional estimated scale. This changed the fitted parameter count and objective; the values below and the dashboard use the final settings.

- Optimizer code 0, relative convergence; objective 932.982.
- Maximum absolute gradient 0.00213; SD report succeeded and Hessian was positive definite.
- 20 fixed effects, 265 random effects; fit time about 12 seconds.
- The NAFO 3M cod preliminary comparison dashboard was a local output of this review.

The comparison covers 38 common years (1988–2025). Percent differences and correlations are descriptive; age-specific mean percent differences can be inflated when official values are near zero.

| Metric | Comparison | Mean absolute % difference | Median absolute % difference | Terminal difference | Trend correlation |
|---|---|---:|---:|---:|---:|
| F at age | matched ages 2–8+ | 1,057.2 | 24.7 | −30.5% | 0.861 |
| Fbar | approximate: both ages 3–5, but tinyAM weights by abundance | 286.4 | 18.0 | −51.7% | 0.787 |
| N at age | matched ages 2–8+ | 28.2 | 20.2 | +47.7% | 0.969 |
| Total abundance | approximate common age range 2–8+ | 28.9 | 12.6 | +59.1% | 0.964 |
| Biomass | approximate common age range 2–8+ | 19.9 | 11.3 | +51.7% | 0.962 |
| Recruitment | approximate: tinyAM age-2 N vs source age-1 recruitment | 43.4 | 21.9 | −5.3% | 0.954 |
| SSB | approximate mature biomass over ages 2–8+ | 18.4 | 15.3 | +33.8% | 0.986 |

M is unavailable as an estimated-M comparison because tinyAM fixes the source prior-median age values. The source report's SSB intervals are central 80% intervals; age-specific N and F outputs have no tabulated intervals, so their uncertainty is not directly comparable with tinyAM's SD report.

## 3NO cod and 3LNO American plaice fit attempts

The final-settings 3NO default fit returned after 599.7 seconds but failed numerical checks: optimizer code 1 (`false convergence (8)`), objective 1621.154, maximum gradient 2162.5, and non-positive-definite Hessian. An SD report object was returned, but the fixed-parameter covariance was not finite, so uncertainty checks failed. The policy-permitted source-start retry was then attempted and interrupted after approximately 30 minutes without returning a fit or retry diagnostics. An earlier attempt with the initial SD formulas also failed with NA/NaN evaluations; those results are retained separately and are not substituted for the final-settings diagnostics.

The earlier 3LNO 2021 default fit converged with a positive-definite Hessian. Residual spread and adjacent-year correlation were flagged. The historical tables alone did not support annual comparisons.

The 2026-12-23 review uses the historical ADAPT curves in Figures 19 and 20 of [SCR 21/035](https://www.nafo.int/Portals/0/PDFs/sc/2021/scr21-035.pdf), checked against a separate backward VPA. Compare trends only. The total-abundance scale is millions of fish, despite the printed thousands label. The graph's mean F for ages 9–14 lacks the population weights needed for the usual common-definition comparison. No annual N or F surfaces are inferred from the terminal parameters. The 2026 monitoring record remains separate.

The initial translation estimated a separate F for the 15+ group beyond the survey age range. Despite passing numerical checks it estimated 5.43 × 10^15 thousand fish in that group in 1960. The revised recipe applies the assessment's ratio of 1.0 for F at age 15+ relative to age 14 (p. 6) and summarizes ages 9–14. All observations and default starts are unchanged.

With shared terminal F, the default run gave a positive-definite Hessian and optimizer code 0 but a maximum gradient of 0.0211, above 0.01. One manual continuation from that same fit reached a maximum gradient of 0.000989 with a positive-definite Hessian. Both objectives were 1780.643 to three decimals. No official estimates were used as starts. The continuation's median absolute SSB difference was 0.50% over 1960–2020. Recruitment was 36.9% lower in 2020. The 61-year totals and spawning biomass are approximate graph readings. Keep the continuation separate from the registered run.

To repeat the manual check, start at the tinyAM repository root with the
December 2026 review release selected. Keep the continuation in memory.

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

The review recorded the historical fit outcomes in
`results/preliminary/nafo_fit_diagnostics.csv` and the corresponding
local initialization records. The 153 expectations passed at the time
of review, including the [redfish input check](../../translation_checks/common/stock_inputs_and_readiness.R).
