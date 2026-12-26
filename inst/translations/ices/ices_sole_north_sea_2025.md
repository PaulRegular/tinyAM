### North Sea sole: 2025 ICES Stock Synthesis assessment

| Component | Official assessment | tinyAM representation | Main difference |
|---|---|---|---|
| Years and ages | The model spans 1957-2024 and ages 0-10+, with recruitment at age 0. | Fit 1957-2024 at ages 1-10+, retaining the age-10 plus group. | Age 0 is omitted because no catch or F-at-age is reported there; recruitment is compared using same-year N at age 1. |
| Recruitment and N | Beverton-Holt recruitment with fixed steepness 0.6646 and the Stock Synthesis population structure. | Use a random walk for log recruitment, an IID cohort-survival process, and exponential initial abundance. | tinyAM cannot hold steepness fixed; estimating both Beverton-Holt curve parameters produced a non-positive-definite Hessian, so the fit uses the simpler recruitment process instead. |
| F | Landings and discards have separate selectivity; landings selectivity varies through time, while both are constant from age 5 onward. Fbar covers ages 2-6. | Use separate F random walks for ages 1-4 and one shared walk for ages 5-10. Report Fbar for ages 2-6. | The common plateau is retained in a combined-fleet model. |
| M | Fixed age-specific Lorenzen mortality. | Use the same fixed age-specific M values. | M is an input in both representations, not an estimated tinyAM process. |
| Catch | Separate landings and discard catch-at-age streams; discards begin in 2002. | Sum the available catch streams by age, using reported landings alone before the discard series begins. Fit one shared catch observation SD. | The fleets and their separate likelihoods are combined; no missing discard values are added to the database. |
| Surveys and q | BTS and COAST (SNS + DYFS) age-specific Q3 indices, with q constant from age 5 onward; aggregate biomass indices are also used. | Fit the age-specific series, with a separate q for ages 1-4 and a shared q for ages 5-10 in each survey. | Aggregate indices are omitted to avoid fitting closely related aggregate and age-specific series together. The source index multiplier is not reported, so its scale is retained. |
| Biology and SSB | Annual stock weights, fixed maturity, and start-of-year SSB. | Retain source weights, maturity and start-of-year timing. | The common-definition SSB comparison uses ages 1-10; source native SSB includes age 0. |

The 2026 ICES record is summary-only. The 2025 report is the latest detailed assessment used here; later summaries are not mixed into the fitted period.
