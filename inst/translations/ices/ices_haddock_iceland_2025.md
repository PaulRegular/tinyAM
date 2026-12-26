### Icelandic haddock

The curated tinyAM fit uses **1979–2024 and ages 1–12+** from the 2025
benchmark assessment. The official population estimates extend through 2025.
Detailed catch and biological inputs end in 2024.

**Spawning biomass.** Compare mature biomass on 1 January using abundance,
stock weights and maturity at age. The official spawning biomass allows for
40% of annual fishing mortality and 30% of annual natural mortality before
spawning. The age tables alone cannot identify the official reference
biomass of fish at least 45 cm long.

#### Curated model assumptions

| Component | Benchmark SAM | tinyAM | Interpretation |
|---|------|------|------|
| Abundance | Recruitment at age 1 and annual variation in cohort survival | Random walk for recruitment and independent survival deviations | Initial abundance at older ages is freely estimated. |
| Fishing mortality | Selectivity varies over time | Random walks with correlated changes across ages | The exact SAM covariance and parameter sharing remain uncertain. |
| Natural mortality | Fixed at 0.2 per year | Same at all ages and years | Agreement reflects a shared input. |
| Catch | Commercial numbers at age | Lognormal errors with one shared SD | The same error scale applies to all ages. |
| Surveys | IS-SMB in March and IS-SMH in October | Catchability by survey and age, one error SD per survey | The published indices retain their original scales. Physical units remain uncertain. |
| Biology | March stock weights and maturity, separate commercial catch weights | Stock weights for biomass and yield | Stock weights and maturity before 1985 use the 1985 values. |

**Survey timing.** We used 0.20 of the year for March and 0.80 for October.
These estimates come from the survey months. Exact SAM timing was unavailable.
