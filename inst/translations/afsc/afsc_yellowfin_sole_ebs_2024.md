### Eastern Bering Sea yellowfin sole

AFSC Model 23.0 covers 1954–2024 and both sexes. We fit **female ages
1–20+ over 1975–2023**. Sex-specific catch compositions start in 1975.
The VAST biomass series starts in 1982.

**Observations.** We convert biomass to numbers with age proportions and
weights from both sexes. Fitting females alone avoids assuming a constant
sex ratio for spawning biomass and combining fixed female mortality with
estimated male mortality. The source repeats the 2022 catch proportions
in 2023.

#### Curated model assumptions

| Component | AFSC 2024 | tinyAM |
|---|---|---|
| Abundance | Free initial numbers and deterministic survival by sex | Same treatment for females |
| Recruitment | Age-1 Ricker penalty in 1978–2018, log SD 0.6 | Independent age-1 recruitment with constant median and estimated SD |
| Fishing mortality | Annual changes in logistic selectivity, shared F at ages 17+ | Annual intensity with the same plateau and four selectivity periods starting in 1975, 1985, 1990 and 2008 |
| Natural mortality | Fixed female rate of 0.12 and estimated male rate | Fixed female rate of 0.12 |
| Catch | Biomass and joint age and sex proportions | Positive female numbers with AR(1) errors across ages and separate log SDs for 1–6, 7–16 and 17–20+ |
| Survey | Midyear biomass and January age proportions | Midyear indices, age-specific SD multipliers and logistic selectivity constant from age 17 |

**Catchability.** We retain temperature, survey start date and their
interaction. The fit omits the prior on catchability.

**Comparison.** The paper uses female ages 2–20+ over 1982–2023 for
abundance, May 1 spawning biomass and abundance-weighted fishing mortality.
It compares age-2 entry even though both models recruit at age 1.
