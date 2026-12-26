### Icelandic cod: 2026 MFRI assessment

| Component | Official assessment | tinyAM representation | Main difference |
|---|---|---|---|
| Years and ages | Catch-at-age covers 1955-2025 at ages 3-14; the March index and population estimates extend to 2026. | Fit 1955-2026 at ages 3-14. | The 2026 year has no catch-at-age; the age-14 terminal group is not treated as a plus group. |
| Catch | Numbers-at-age are aggregated across 20 métiers. | Retain the published aggregated catch-at-age. | The component métiers and their separate likelihood weights are unavailable. |
| Surveys | March (IS-SMB) covers ages 1-14; October (IS-SMH) covers ages 3-13 and has no 2011 survey. | Keep March ages 3-14 and October ages 3-13. Use sampling fractions 0.2 and 0.8 and AR(1) age errors within each survey. | The timing comes from the historical MUPPET configuration. A single correlation per survey approximates within-year dependence. Zero values are excluded from the lognormal likelihood. |
| N and recruitment | The source estimates age-3 recruitment and age-specific population numbers. | Use deterministic cohort survival and a random-walk recruitment process. | Source migration events and exact process configuration are not reproduced. |
| F | MUPPET describes a temporal random walk with selectivity periods. | Fit correlated annual random walks across ages and define mean F over ages 5-10. | Adjacent ages can respond to common fishing pressure. The model omits the source selectivity periods. |
| M and biology | M is fixed at 0.2; the source reports stock, spawning-stock and catch weights, and maturity. | Use fixed M, stock weights and maturity. | tinyAM uses one weight surface for population and SSB and does not apply source pre-spawning F/M fractions. |
| Outputs | Official tables report SSB, B4+, recruitment, N-at-age and F-at-age. | Compare SSB, age-3 recruitment, N/F at age and derived total abundance over ages 3-14. | Age-specific uncertainty is unavailable; B4+ is retained as a native output but is not equivalent to tinyAM total biomass. |

The 2026 report narrative gives SSB of 371,000 tonnes, while its machine-readable summary table gives 377,277 tonnes. The database retains the table value and flags the difference. The report also describes pre-1985 stock weights and maturity as held at 1985 values, while the published tables show varying values; those table values are preserved unchanged. The exact fitted 2026 MUPPET object and full observation covariance were not recovered.
