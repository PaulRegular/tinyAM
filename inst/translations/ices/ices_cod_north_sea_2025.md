### Northern Shelf cod

ICES fits separate populations for the Northwestern, Southern and Viking
substocks through 2025. The curated tinyAM model combines them into **one
population at ages 1–7+**. It covers **1983–2022**, the years with complete
natural mortality inputs.

**Survey coverage.** We use the mixed Q3 and Q4 survey at year fraction
0.75. The other six index series measure substock abundance or recruitment.
We allow catchability to rise or remain constant with age. This constraint
prevents dome-shaped catchability in the reduced model. The official
catchability estimates are unavailable.

#### Curated model assumptions

| Component | ICES SAM | tinyAM | Interpretation |
|---|---|---|---|
| Abundance | Random-walk recruitment at age 1 and separate substock dynamics | Random-walk recruitment, independent survival deviations and free initial abundance | All older ages share one survival SD. |
| Fishing mortality | Linked substock selectivity and fishing pressure changing over time | Correlated random walks by age | One age pattern represents all substocks. |
| Natural mortality | Estimated from supplied observations | Fixed at the supplied values by year and age | Mortality uncertainty is omitted. |
| Catch | Combined numbers at age and additional composition observations | Combined numbers at age with one lognormal error SD | The fit omits substock and quarterly compositions. |
| Survey errors | Seven index series | Supplied relative SDs for the mixed survey with one scale | Inference relies on a single survey. |
| Biology | Substock weights and maturity | Arithmetic mean of available values by year and age | Combined inputs weighted by abundance are unavailable. |

**Official comparisons.** We sum abundance, recruitment, biomass and catch
over substocks. We weight mortality at each age by abundance at that age
and mean fishing mortality by abundance at ages 2–4. Substock uncertainty
is unavailable for these combined estimates.
