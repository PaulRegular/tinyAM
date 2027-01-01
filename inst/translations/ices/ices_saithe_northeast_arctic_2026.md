### Northeast Arctic saithe: official 2026 ICES SAM assessment

| Component | Official assessment | tinyAM representation | Reason for difference |
|---|---|---|---|
| Years and ages | Fitted years 1960-2025; ages 3-12+, with recruitment at age 3. | Fit the same years and ages, with age 12 as the plus group. | The separate 2026 forecast is not part of the historical fit. |
| N and recruitment | Beverton-Holt recruitment with a three-year SSB lag; separate recruitment and survival variances; no initial process density. | IID recruitment deviations around a three-year-lag Beverton-Holt curve, IID survival deviations and integrated initial states. | The boundary states have no separate initial density. |
| F | Log-F random walk with AR(1) correlation across age increments; ages 3-7 have separate states and ages 8-12 share one state. Fbar covers ages 4-7. | Correlated log-F random walks across ages, with one state for ages 8-12 and separate states for younger ages; Fbar covers ages 4-7. | A common innovation SD applies to all F states. |
| M | Fixed M=0.2 per year at ages 3-12. | Use the same fixed annual M surface. | M is an input, not an estimated comparison. |
| Catch | One catch-at-age series in thousand fish, with a shared lognormal SD and a prediction-variance link. | Retain the catch-at-age observations and estimate one lognormal SD. | The prediction-variance link is not represented. |
| Acoustic indices | Two Norwegian acoustic surveys, ages 3-7, at sampling time 0.8; FLT13 errors are independent and FLT14 errors are AR(1) across age. Relative precision weights are available for part of FLT14. | Retain both surveys, source timing, source q-sharing by age, and relative precision weights; estimate one SD per survey. | Estimate AR(1) age correlation in FLT14 only. Unweighted rows use the source model's unit multiplier. |
| Biology and SSB | Annual stock and catch weights, maturity, and spawning fractions are supplied; no mortality occurs before spawning. | Retain the source annual biological surfaces and compare SSB at the same beginning-of-year timing. | Native SSB uncertainty is retained only for the official reference. |
| Other outputs | SAM reports N-at-age, F-at-age, fitted observations, q, recruitment, SSB, total biomass and arithmetic Fbar. | Compare available age-specific and aggregate outputs; derive total abundance from N-at-age. | Derived abundance has no propagated uncertainty; Fbar definitions differ. |

We retain the reported acoustic index scale because its physical unit is unresolved. The fit uses only precision weights matched to observations. The correspondence between the raw StoX coefficients of variation and these weights by year and age remains uncertain.

The reference intervals for abundance and fishing mortality at age use a normal approximation on the log scale. SAIO converts the SAM log-scale standard errors to the original scale by the delta method.
