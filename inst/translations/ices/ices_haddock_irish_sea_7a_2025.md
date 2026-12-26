### Irish Sea haddock: 2025 ICES ASAP assessment

| Component | Official assessment | tinyAM representation | Main difference |
|---|---|---|---|
| Years and ages | 1993-2024, ages 0-5. | Fit 1993-2024 and ages 0-5, with age 5 as the plus group. | The source grids are retained. |
| N and recruitment | Single-fleet ASAP; recruitment is at age 0. | Use deterministic cohort survival and random-walk recruitment at age 0. Initialize abundance with an exponential age profile. | This approximates catch-at-age cohort accounting. Recruitment penalties and initial conditions may differ. |
| F and M | Fbar ages 2-4; M is based on Lorenzen (1996). | Fit separate age and year effects for log F. Use mean ages 2-4 and fixed 2016 Lorenzen M. | A common age pattern approximates the four native selectivity blocks. Final-fit M values remain uncertain. |
| Catch | Catch numbers-at-age; landings and discards are combined in the model catch. | Retain catch-at-age with one estimated lognormal observation SD. | Catch scale is inferred as thousands of fish from table values. |
| Indices and q | NIGFS-WIBTS-Q1, NIGFS-WIBTS-Q4, NI-MIK and UK-FSPW with age ranges and survey-specific likelihood settings. | Keep all four series and estimate survey-age q and survey-specific observation SDs. | Native index multipliers are unstated; CV/ESS settings and the complete ASAP likelihood are simplified. |
| Biology and SSB | Annual stock weights and female maturity are reported. | Use the reported age-specific tables to calculate tinyAM mature biomass. | Stock-weight units are inferred and spawning-time details are not fully documented. |
| Reported comparisons | Aggregate recruitment, SSB and Fbar are available with 95% intervals. | Compare those aggregate series; N-at-age and F-at-age panels are unavailable. | The published sources do not provide those age-specific population outputs. |

The report table includes missing survey cells and zeros. Missing cells are excluded from the analysis observation table. tinyAM treats zero observations as missing under its lognormal likelihood. Source values remain unchanged in the database.

The source reports aggregate outputs only. Age-specific abundance and fishing mortality cannot be checked against the official model.
