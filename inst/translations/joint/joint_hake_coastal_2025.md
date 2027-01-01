### Joint US–Canada coastal Pacific hake, 2025

The 2025 base assessment uses Stock Synthesis. The tinyAM model covers
1975–2024 and ages 2–15+. We convert the percentages within each sample
to proportions and reconstruct numbers at age from biomass and weights
before selecting ages 2+. Body and reproductive weights are constant
across ages 15–20+ within a year, so pooling those ages preserves biomass.
We assume half the fish are female to calculate January spawning biomass.

**Population model.** Recruitment enters at age 2 with independent log
deviations and a fixed SD of 1.4. Older fish follow deterministic survival.
Annual fishing mortality follows correlated random walks by age. A single
Gaussian effect with SD 0.1 represents uncertainty in log natural mortality
around −1.60944.

**Survey.** Stock Synthesis estimates selectivity and a scalar catchability.
Each tinyAM catchability combines both effects, with separate values
at ages 2–5 and one value for ages 6+. The logit link bounds them below
one. Estimates near one with broad intervals indicate weak identification.

We apply the annual survey log SD to each age and assume independent
errors despite the shared biomass total. Stock Synthesis estimates extra
variance for the aggregate index and fits age compositions separately.

**Official comparisons.** The source reports marginal posterior medians.
We pool older ages, calculate female mature biomass from reported numbers
and compare age-2 abundance with age-2 entry. Sums of marginal medians can
differ from the posterior median of a total. Joint draws and official
fishing mortality at age are unavailable.
