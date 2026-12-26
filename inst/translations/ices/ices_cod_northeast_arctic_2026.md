### Northeast Arctic cod, 2026 assessment

The Joint Russian–Norwegian Arctic Fisheries Working Group fitted SAM to
ages 3–15. The tinyAM fit covers **1946–2026 and ages 3–12+**. Age 12+
matches the survey grouping. Stock weights, maturity and natural mortality
retain the detail at ages 12–15 within this group.

#### Curated model assumptions

| Component | Official assessment | tinyAM |
|---|---|---|
| Abundance | Stochastic recruitment and survival, with no density for initial states | Random-walk recruitment, independent survival deviations and free initial abundance. Treating initial abundance as latent gave results sensitive to starting values. |
| Fishing mortality | Random walk with a separate SD at age 3 and shared states at some older ages | Independent changes by age. Age 3 has its own SD and older ages share one SD. Each modelled age has its own state. |
| Natural mortality | Background mortality and externally estimated cannibalism | Fixed official values by year and age. |
| Catch | Residual catch at age through 2025 | Independent lognormal errors with one SD. Missing catches, including 2026, contribute no likelihood. |
| Surveys | Five series with correlated errors at neighbouring ages | Each survey has its own SD and AR(1) correlation across ages. Ages 11 and 12+ share catchability within each survey. |

**Comparison.** Both models use spawning at the start of the year.
Compare survey observations at 12+ with predictions summed over the same
ages. The short-term recruitment forecast falls outside the fitted series.
