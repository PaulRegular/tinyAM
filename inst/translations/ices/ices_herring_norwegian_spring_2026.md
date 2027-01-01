### Norwegian spring-spawning herring: official 2026 SAM assessment

| Component | Official assessment | tinyAM representation | Reason for difference |
|---|---|---|---|
| Years | Catch-at-age is fitted through 2025; reported N and F estimates extend through 2026. | Fit 1988–2025. | The fit uses the available catch period; comparisons use the common fitted years. |
| Ages | Ages 2–12+, with recruitment at age 2. Source catch and biological tables retain detail through 15+. | Ages 2–12, with age 12 as the plus group. | Catch and index numbers older than 12 are summed; age-12 weight and maturity represent the plus group. |
| N | The official assessment uses SAM's age-structured population process; the exact configuration was not recovered. | IID abundance process with freely estimated initial abundance. | tinyAM does not reproduce the unavailable SAM transition and initial-state settings. |
| F | SAM estimates age-specific fishing mortality; the detailed process configuration was not recovered. | Random-walk F with age-specific states and Fbar ages 5–12. | The F process and age sharing approximate the source model. |
| M | Standard M is 0.9 per year at age 2 and 0.15 per year at ages 3+; the report notes annual stock-annex deviations. | Supply the standard age pattern as fixed M. | Annual stock-annex deviations were not recovered. |
| Catch | One aggregate catch-at-age series in thousand fish, with age-specific sampling errors. | Fit the source catch-at-age in tinyAM's lognormal likelihood with one shared observation SD. | tinyAM estimates its own error rather than applying SAM's external relative errors. |
| Index | Numerical NASF, IESNS Barents, IESNS Norwegian Sea, and BESS abundance-at-age series are available. IESNS Barents is fitted at age 2 only; RFID values are shown only in a figure. | Retain the four numerical series with q by survey and age and observation SD by survey. | RFID is omitted because numeric values could not be recovered; SAM's q sharing and external error weights are not reproduced. |
| Weights and maturity | Annual stock and catch weights; maturity varies by birth cohort. | Use annual stock weights and map maturity cohort to calendar year using cohort = year - age. | Age-12 weight and maturity represent the plus group because older single-age abundance is unavailable. |
| SSB | The report supplies SSB and Fbar summaries; Fbar covers ages 5–12+. | Calculate SSB using tinyAM's fixed M surface and default spawning time. | The source's spawning-time and annual M adjustments are not fully available. |

Relative standard errors are retained in the database but are not applied in this fit.
