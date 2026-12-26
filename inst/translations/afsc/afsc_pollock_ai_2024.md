### Aleutian Islands pollock

AFSC Model 15.1 covers 1978–2024 and ages 1–15+. We fit **1978–2018**
at the same ages. The matching age compositions end in 2018. Subsequent
aggregate observations still inform the official historical estimates.

#### Curated model assumptions

| Component | AFSC 2024 | tinyAM |
|---|---|---|
| Abundance | Equilibrium initialization and deterministic survival | Exponential initial numbers and deterministic survival |
| Recruitment | Beverton–Holt relationship, steepness 0.7 | Independent log recruitment with constant mean and SD 0.6 |
| Fishing mortality | Annual intensity and four selectivity periods, plateau at age 8 | AR(1) variation in log intensity and one logistic curve with the same plateau |
| Natural mortality | One constant with prior mean 0.2 and CV 0.2 | One shared rate with a lognormal prior matching those moments |
| Catch | Total biomass and separate age compositions | Numbers at age reconstructed with annual catch weights |
| Survey | Biomass and age proportions, catchability normalized at ages 5–12 | Estimated catchability at ages 1–4 and fixed at 1 for older fish. Midyear sampling approximates summer timing. |

**Biology.** We use annual survey weights for population biomass because
the current population weight vector was unavailable. Both models use the
Gulf of Alaska female maturity schedule, a female fraction of 0.5 and
March 1 spawning. Different weights limit comparability.

**Fishing mortality.** The source lacks historical fishing mortality at
age. The published arithmetic mean and tinyAM's abundance-weighted mean
have different definitions.
