### Southern Gulf of St. Lawrence spring-spawning herring, 2024

Both models cover **1978–2023, ages 2–11+**. The comparison uses January 1
mature biomass at ages 4 and older. The [DFO rebuilding plan](https://www.dfo-mpo.gc.ca/fisheries-peches/ifmp-gmp/herring-hareng/2025/herring-4t-hareng-eng.html)
also reports April 1 spawning biomass. That series reflects survival
to spawning and is the only one of the two with published posterior limits.

| Component | tinyAM treatment |
|---|---|
| Recruitment and survival | Estimate age-2 recruitment freely in 1978 and apply independent deviations with log SD 0.5 thereafter. Estimate independent survival deviations and exponential initial abundance. |
| Fishing mortality | Correlated random walks across ages approximate the official model's three periods of logistic selectivity. |
| Natural mortality | Separate log-scale walks for ages 2–6 and 7–11+ with increment SD 0.075. We fix the initial rates at 0.2 where DFO uses priors. |
| Catch | Sum fixed- and mobile-gear catches and fit numbers at age with a single lognormal SD. DFO fits total catch and age compositions separately. |

**Indices.** We fit fixed-gear catch per unit effort at ages 4–10 and
acoustic observations at ages 4–8, using approximate year fractions of
0.25 and 0.75. Each survey has a non-decreasing catchability curve and a
separate error SD. Only fixed-gear catchability varies over time. We
estimate its random walk SD where DFO specifies 0.1.

**Stock weights.** We weight each gear's mean by catch numbers, interpolate
gaps within age and take geometric means of adjacent cohort weights.
The first year and youngest age use same-year values. The official
gear-weighting rule is unavailable.

The 2022 and 2023 recruits had no positive catch observations and were
too young for the surveys. Their estimates equal the fitted median.
The 2026 advice is a separate record.
