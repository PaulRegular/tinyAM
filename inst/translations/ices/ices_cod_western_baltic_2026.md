### Western Baltic cod: 2026 WGBFAS assessment

| Component | Official assessment | tinyAM representation | Reason for difference |
|---|------|------|------|
| Years | SAM covers catch through 2025 and estimates through 2026. | Fit 1985-2023. | Stock weights for age 7+ in 2024 and 2025 are blank in the report and zero in the fit. |
| Ages | The population covers ages 0-7+, with age-1 recruitment. | Start at age 1 to match reported recruitment. | This excludes age-0 observations and the FEJUCS index. |
| N | The native fit includes age 0. | IID N process, exponential initialization and IID recruitment. | The translation starts one age later. |
| F and M | F is considered unreliable for advice; the report supplies an age-specific M vector. | Fit independent log-F random walks at ages 1, 2, 3, 4 and 5-7 with fixed source M. | The groups match the fitted SAM states. ICES relies on harvest rate for advice. |
| Catch | SAM uses catch at ages 1-7+ in thousands of fish. | Keep the fitted inputs, including 197 thousand fish at age 2 in 2022 and missing catch at age 6 in 2023. | The printed table gives 198 thousand and zero. The translation omits the SAM likelihood weight of 0.1 from 2020 onward. |
| Surveys | BITS Q1 ages 1-4+ and Q4 ages 0-4+; the report specifies a 2001 start. | Fit Q1 and Q4 ages 1-3 from 2001. Use native timing and AR(1) errors over age in Q1. | The SAM object also contains earlier observations. The pooled 4+ group cannot be split among ages 4-7, and age 0 lies outside this grid. |
| Biology | SAM calculates SSB at the start of the year. | Use SAM stock weights, maturity and fixed M with zero mortality before spawning. | Age 0 has zero maturity, so omitting it leaves the SSB definition unchanged. |
| Outputs | The native fit confirms that the tables labelled total mortality give F and Fbar. | Compare common-age N and F, recruitment and SSB through 2023. Count the shared older F state once per year. | The arithmetic Fbar over ages 3–5 differs from the population-weighted mean in tinyAM. |

This restricted comparison uses the catch, survey observations, survey timing and biology from the 2026 SAM fit. Published tables supply the population estimates.
