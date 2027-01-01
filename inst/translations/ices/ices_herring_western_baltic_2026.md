### Western Baltic spring-spawning herring, 2026 assessment

The curated fit covers **1991–2025 and ages 0–5+**. SAM follows fish
through age 8+. We pool at 5+ to match the IBTS/BITS Q1 survey.
Summing HERAS ages 5 and 6+ preserves their total. Fitting one lognormal
error to the sum changes the likelihood. The sensitivity fit with
`plus_age = 4` pools at 4+ and averages fishing mortality over ages 2–4.

#### Curated model assumptions

| Component | Official assessment | tinyAM |
|---|---|---|
| Abundance | Hockey-stick recruitment with separate survival variance at older ages | Random-walk recruitment, independent survival deviations with a shared SD and free initial abundance. |
| Fishing mortality | Correlated changes across ages, a shared state at 7 and 8+, and mean fishing mortality over ages 2–5 | Correlated random walks to age 5+. The oldest rate applies to the whole group, which changes the interpretation of mean fishing mortality. |
| Catch | Numbers in thousands with three lognormal SD groups | Sum ages 5 and older. Retain separate SDs for ages 0, 1 and 2+. |
| Surveys | HERAS, GERAS, N20 and IBTS/BITS Q1 | Pool HERAS ages 5 and 6+. Retain sampling times, catchability groups and IBTS/BITS precision factors. Use unit SD multipliers where unavailable. Survey errors are independent across ages. |
| Biology | Fixed mortality and maturity by age, annual weights and survival to spawning | The oldest retained age supplies the fixed mortality, weight and maturity for the plus group. |

**Spawning biomass.** The comparison uses abundance at the start of the
year with consistent age groups. SAM applies 16.8% of fishing mortality
and 25% of natural mortality before spawning over the full age range.
