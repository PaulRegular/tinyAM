### Flemish Cap cod, NAFO Division 3M, 2026

The comparison covers 1988–2025 and ages 1–8+. The model uses positive
catch observations and the EU Flemish Cap survey. We omit the 2018
survey because the missing age-15 value prevents us from reconstructing
the 8+ index. We use the midpoint of the 0.50–0.58 survey timing interval.

| Component | tinyAM treatment |
|---|---|
| Recruitment and survival | Random walk at age 1, free initial abundance and deterministic cohort survival. |
| Fishing mortality | Correlated AR(1) deviations by age. Age 1 has no fishing mortality state. Ages 7 and 8+ share one state. |
| Natural mortality | Fixed at the age-specific prior medians used in the official model. We exclude the posterior estimates from the mortality comparison. |
| Catchability | Separate groups for ages 1, 2, 3 and 4+. Only age 1 has an estimated abundance exponent. |
| Observation errors | Fixed log SDs of 0.1980422 for catch and 0.2935604 for the survey. |

Both assessments report mean fishing mortality for ages 3–5. NAFO gives
each age equal weight and tinyAM weights by abundance. We calculate
reference biomass and spawning biomass using the translated weights and
maturity at the start of each year. The intervals in NAFO's Table 7
span the central 80% of the posterior.
