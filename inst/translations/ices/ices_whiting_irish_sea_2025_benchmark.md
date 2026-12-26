### Irish Sea whiting: 2025 ICES SAM benchmark

| Component | Official assessment | tinyAM representation | Main difference |
|---|---|---|---|
| Years and ages | SAM fits 1980–2023 at ages 0–6+, with age 6 as the plus group for catch and two NIGFS indices. | Fit the same years and ages with age 6 as the comparison plus group. | The age-0-only NIMIK series is retained as observed. |
| Recruitment and N | Recruitment is at age 0; SAM separates age-0 process variance from the shared ages 1–6 variance. | Use a random-walk recruitment process and an IID N process with integrated initial states. | First-year states have no separate initial density. |
| F and M | SAM estimates age-specific F with AR(1) correlation across ages and reports Fbar for ages 1–3; M is fixed at ages 0–6. | Use correlated random walks across F ages and retain the source M surface. | tinyAM does not reproduce the full SAM correlation and variance structure. |
| Catch | Total commercial catch-at-age is fitted with one shared lognormal SD. | Keep catch-at-age and use one shared catch SD. | No extra catch-age SD groups are introduced. |
| Surveys and q | NIGFS-Q1, NIGFS-Q4 and NIMIK are fitted at timing 0.23, 0.855 and 0.48; q is shared by source age groups. NIGFS residuals are AR-correlated across ages. | Keep all three surveys, timing, q groups and NIGFS relative precision weights. | Estimate an AR(1) age correlation in each NIGFS survey. NIMIK remains independent and retains its two missing observations. |
| Biology and SSB | SAM supplies annual stock/catch/landings/discard weights, maturity, fixed M and spawning-time fractions. | Use the recorded stock weight, maturity and fixed M surfaces. | Source SSB is retained with its native confidence interval; tinyAM uses its own fitted population and shared biology. |

The 2025 SAG summary series is stored separately and the comparison uses the benchmark reference.
