### Eastern Bering Sea northern rock sole

AFSC Model 24.2 covers 1975–2024 and both sexes from age 1. The curated
model follows **females aged 5–20+ during 1982–2023**. This range has survey
biomass, age samples and positive catch weights.

**Observations.** We convert biomass to numbers with the age proportions
and weights of both sexes, then retain female observations. We fit a
common catch SD and one multiplier on the annual survey log SDs. This
omits composition covariance and ageing error.

#### Curated model assumptions

| Component | AFSC 2024 | tinyAM |
|---|---|---|
| Abundance | Free initial numbers, deterministic survival by sex | Same treatment for females |
| Recruitment | Age-1 Ricker relationship in 1978–2018, log SD 0.6 | Independent age-5 recruitment with constant median and log SD 0.6 |
| Fishing mortality | Annual changes in selectivity, male offset and a plateau at age 17 | One logistic female curve with the same plateau and AR(1) annual changes in log intensity |
| Natural mortality | Estimated separately by sex, female estimate 0.192 | One female log mortality with prior mean log(0.15) and SD 0.2 |
| Survey | Prior on catchability, midyear biomass and January age proportions | Estimated level and logistic selectivity at midyear |

**Spawning biomass.** We use the female weights and maturity directly on
February 1. The comparison uses rounded official numbers and mortality
estimates. We cannot propagate uncertainty from the available summaries.
