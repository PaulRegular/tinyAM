### American plaice in 4T, 2016

The DFO virtual population analysis (VPA) and tinyAM cover **1976–2015,
ages 4–16+**. The VPA reconstructs abundance from catches and terminal
estimates. The forward model estimates initial abundance at each age and
a random walk for recruitment at age 4.

| Component | tinyAM treatment |
|---|---|
| Catch | Keep the seven small positive catches in the original data and fit all catches including discards with a fixed log SD of 0.05. |
| Fishing mortality | Random walks with correlated increments across ages. Ages 15 and 16+ share fishing mortality. |
| Natural mortality | Separate log-scale random walks at ages 4–9 and 10+, each with increment SD 0.075. Initial lognormal priors match the VPA means of 0.6 and 0.3 and SD of 0.05. |
| Surveys | Separate catchability and log SD by survey and age. Keep the original September and August survey times and omit the uncalibrated 2003 research vessel survey. |

**Catchability.** We divide mobile Sentinel observations by exp(0.5) before
applying the logit link. Multiply Sentinel catchability, observations and
predictions by exp(0.5) to recover the original scale. The research vessel
catchability limit is 1.

**Reference estimates.** We weight the two published fishing mortality
medians by January abundance in Table 7. We also use the table to calculate
spawning biomass with the original January weights and maturity. The 2015
sum is 59,900 t and the published posterior median is 55,023 t. The
[published recruitment series](https://www.dfo-mpo.gc.ca/fisheries-peches/ifmp-gmp/groundfish-poisson-fond/american-plaice-plie-canadienne-eng.html)
gives 397 million age-4 fish in 2015, compared with 528 million in Table 7.
