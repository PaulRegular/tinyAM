### Gulf of Alaska pollock

The curated tinyAM model follows AFSC Model 23d for the Western, Central and
West Yakutat areas. Both models cover **1970–2024 and ages 1–10+**.

**Survey catchability.** We estimate an environmental time series from 40
measurements using an AR(1) process and a fixed measurement SD of 0.02.
It affects only the Shelikof winter acoustic survey. Only the ADF&G trawl
survey has a catchability random walk. We retained the logit link after
a trial with the official log link failed the Hessian check. The reconstructed
indices may provide little information to separate catchability from
absolute abundance.

#### Curated model assumptions

| Component | AFSC Model 23d | tinyAM | Interpretation |
|---|---|---|---|
| Abundance | Independent recruitment deviations with log SD 1.3 and deterministic survival | Same SD and survival, exponential initial abundance | Initial age structure differs. |
| Fishing mortality | Double logistic selectivity with a changing ascending limb | Rising logistic mean with correlated AR(1) deviations | Mean fishing mortality covers ages 3–10. |
| Natural mortality | Fixed by age | Same values | Agreement checks the supplied inputs. |
| Catch | Biomass and age compositions | Published numbers at ages 1–15 pooled to 10+, with one lognormal error SD | The 1975–2023 table rounds to 0.01 million fish. We treat printed zeros as missing. |
| Survey indices | Biomass and age compositions | Numbers at age reconstructed with survey weights, supplied log SDs and one scale per survey | We retain sampling times and omit aggregate indices and pooled Shelikof ages 1–3. |
| Survey selectivity | Separate curves and a bottom-trawl prior | One descending curve for acoustic surveys and one rising curve for trawls | Each survey has its own baseline. We omit the bottom-trawl prior. |
| Spawning biomass | Spawning weights and survival to year fraction 0.21 | Beginning-of-year stock weights | Both use a female fraction of 0.5. |

**Yield and fishing mortality.** The model uses stock weights for biomass
and catch weights for predicted yield and surplus production. The dashboard
shows reported annual catches even in years without age samples.
Direct official F-at-age is unavailable. We reconstructed a partial series
from rounded official numbers at age. This series has no reported uncertainty.
