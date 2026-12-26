### Bering Sea and Aleutian Islands Pacific ocean perch

AFSC Model 24 covers **1960–2024** and ages 3–46+. We use the same
years and the **3–40+** ages reported for observations and abundance.
Older fish contribute to the biological inputs for the 40+ group.

#### Curated model assumptions

| Component | AFSC 2024 | tinyAM |
|---|---|---|
| Recruitment | Two means split at 1990, log SD 0.75, final three recruitments fixed | Same two periods, independent deviations with estimated SD throughout |
| Abundance | Equilibrium initial numbers and deterministic survival | Free initial numbers and deterministic survival |
| Fishing mortality | Annual intensity and penalized bicubic selectivity | Independent random walks at each age |
| Natural mortality | One constant with prior mean 0.05 and CV 0.05 | One estimated constant without the prior |
| Catch | Biomass, age samples and length samples | Numbers from biomass, age proportions and catch weights, with a quadratic age effect on log SD |
| Surveys | Aleutian Islands and eastern Bering Sea slope biomass and age samples | Midyear numbers at age, with separate logistic catchability curves and survey SDs |

**Spawning biomass.** We use the original weights, fitted female maturity,
a female fraction of 0.5 and April 1 spawning. The comparison uses shared
biology. It omits uncertainty in estimated maturity and age composition
above age 40.

**Interpretation.** Without the source priors it may be difficult to
separate natural mortality from catchability. An earlier fit reached its
time limit. Review convergence before using these estimates.
