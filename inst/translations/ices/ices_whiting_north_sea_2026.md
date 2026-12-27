### North Sea whiting, 2026 assessment

The fit covers **1978–2026 and ages 0–6+**. SAM uses ages 0–8+.
Both surveys group fish aged 6 and older. Pooling these ages preserves
total catch and avoids estimating separate fishing mortalities for ages
that the surveys cannot distinguish. We use the same grouping for
predictions and official abundance.

**Natural mortality.** The 2022 numerical surface is extended through 2026
as a fixed assumption in tinyAM. SAM estimates later rates with a Gaussian
Markov random field. Estimating mortality in tinyAM did not produce a
usable fit. Official inputs and outputs remain unchanged.

#### Curated model assumptions

| Component | Official assessment | tinyAM |
|---|---|---|
| Abundance | Random-walk recruitment and a separate survival SD at age 8+ | Estimate initial recruitment as a fixed effect and integrate older initial abundances. Independent survival deviations share one SD. |
| Fishing mortality | Correlated annual changes across ages with one SD | Correlated random walks including one state at 6+. Both models average over ages 2–5. |
| Catch | Observations in thousands through 2025 with SD groups at age 0, ages 1–7 and 8+ | Sum older catches and estimate separate lognormal SDs for age 0, ages 1–5 and 6+. |
| Surveys | IBTS Q1 in 1983–2026 and Q3 in 1991–2025 with age-correlated errors | Retain survey timing, catchability groups, relative SDs and five error SD groups. Use one AR(1) correlation per survey. |
| Biology | Stock weights, catch weights, smoothed maturity and spawning at the start of the year | Use the supplied stock weights and maturity. Biology and supplied natural mortality agree at ages 6, 7 and 8+. |

**Comparison.** The native states extend through 2026. The fit uses
default starting values, with official estimates reserved for comparisons.
The summed predictions at 6+ have no derived uncertainty intervals.
