### Irish Sea cod: official 2026 SS3 assessment

| Component | Official assessment | tinyAM representation | Reason for difference |
|---|---|---|---|
| Years | The assessment spans 1968-2025; catch years 2003-2005 and 2020 are excluded. | Fit 1968-2018 and omit the source-excluded catch years within this period. | The weight surface is complete through 2018. The 2019 age-0 weight is missing, and 2020 weights were not included by the source assessment. |
| Ages | Ages 0-6+, with recruitment at age 0. | Fit ages 0-6+, retaining the age-6 plus group. | The official age range is retained for the supported years. |
| N and recruitment | Stock Synthesis uses a Beverton-Holt relationship with recruitment blocks. | Use age-0 recruitment as a random walk and IID cohort-survival deviations. | Recruitment age is aligned, but the source curve, blocks and initial-state treatment are not reproduced. |
| F | SS3 selectivity follows age-based empirical random walks; older ages follow age 3. | Use an AR1 temporal process with separate mean levels for ages 0, 1 and 2 and a shared age-3+ mean. | The source's selectivity process and exact current settings are not reproduced. |
| M | Fixed age-specific natural mortality: 1.7 at age 0, 0.714 at age 1, 0.68 at age 2, and 0.65 at ages 3+. | Use the published fixed M values. | The source assumption is retained. |
| Catch and indices | Catch-at-age is in thousands of fish. Indices include Q1 ages 1-4, Q4 age 0, and UK FSP Q1 ages 2-6+. | Retain catch-at-age and all three age-specific indices. | The source index scales and current likelihood weights are not fully documented. Observation SDs are estimated by survey. |
| Biology | Landings mean weight is used for the stock and catch; maturity is annual. | Retain source weights and maturity for ages 0-6+, with zero spawning-time survival to represent beginning-of-year mature biomass. | Official SSB timing is not stated, so the SSB comparison is approximate. |
| Available comparisons | The report provides aggregate SSB, age-0 recruitment and Fbar ages 2-4, but no age-specific N/F outputs. | Compare SSB and age-0 recruitment over 1968-2018. | Recruitment is approximate because the source point-estimate convention is undocumented. N/F at age are unavailable; tinyAM's Fbar is abundance-weighted and cannot be reconstructed from the reported Fbar alone. |

This fit preserves the source recruitment age and age-specific observations while avoiding invented values. It does not cover the assessment's 2019-2025 terminal period and does not reproduce the full SS3 likelihood.
