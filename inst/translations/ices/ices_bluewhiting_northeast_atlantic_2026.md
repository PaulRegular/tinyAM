### Northeast Atlantic blue whiting

The curated tinyAM model covers **1981–2026 and ages 1–10+**, matching
the ICES assessment run BW-2026.

**Recruitment in 2026.** The comparison uses the fitted age-1 estimate.
ICES substituted a recruitment assumption for its advice forecast. That
change also affected the forecast spawning biomass.

#### Curated model assumptions

| Component | ICES SAM | tinyAM | Interpretation |
|---|------|------|------|
| Abundance | Recruitment follows a random walk at age 1 | Same recruitment model, independent survival deviations with a shared SD at ages 2–10+ | The fit integrates over initial recruitment and older abundance. |
| Fishing mortality | Correlated annual changes across ages, with ages 9 and 10+ sharing one value | Correlated random walks with one SD across nine states | Mean fishing mortality covers ages 3–7. |
| Natural mortality | Fixed at 0.2 per year | Same at all ages and years | Agreement reflects a shared input. |
| Catch | Commercial numbers at age in thousands of fish | Lognormal errors with four SD groups | Groups cover age 1, age 2, ages 3–8 and ages 9–10+. |
| Survey | IBWSS ages 1–8 at 0.245 of the year | Catchability by age through age 4 and shared at ages 5–8 | Error SDs cover age 1, age 2, age 3, ages 4–6 and ages 7–8. |
| Biology | Annual stock and catch weights, fixed maturity at age | Stock weights for biomass and yield, published maturity | Weight choice affects yield and surplus production. |

**Survey coverage.** The International Blue Whiting Spawning Survey (IBWSS)
covers 2004–2026 except 2010 and 2020. We converted millions of fish to
thousands. Catch and survey errors each have a separate correlation across ages.
