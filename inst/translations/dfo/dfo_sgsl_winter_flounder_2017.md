### Southern Gulf winter flounder: preliminary comparison with Official 2017 Model 2

The research document's main numerical results concern Model 2, although Model 7 has the lowest AIC. The comparison retains that distinction; it does not assert an unambiguous selected run.

| Component | Official Model 2 | tinyAM representation | Reason for difference |
|---|------|------|------|
| Coverage | 1973–2016, ages 2–12+. | Same years and ages. | No later interim survey indicators are treated as a population-model fit. |
| N and recruitment | Deterministic survival, AR1 recruitment with logit(phi) fixed at −4, equilibrium prehistory. | Deterministic survival and the same recruitment phi; exponential initial abundance. | Initial recruitment history and equilibrium F differ. The supplied phi is about 0.018, irrespective of the report's random-walk label. |
| F | One logistic fishery selectivity with annual fishing intensity. | Static logistic age effect plus annual log-F levels. | Source catch-equation solution and catch-total likelihood are not reproduced. |
| M | Two age groups, 2–4 and 5+, estimated in five-year blocks with priors. | Estimate one M per matching age/year cell. | Source priors are omitted; no arbitrary fixed-M baseline is substituted. |
| Catch | Biomass and number compositions, catch-total log-SD 0.1 except 2 in 1984. | Fit the published count surface with those fixed log-SDs. | Applying total-catch SDs independently to age counts is an explicit approximation; it does not reproduce composition errors or their dependence. Published rounded zero counts remain zero. |
| Survey | RV biomass and composition; logistic selectivity changes after 1984; shared q has a prior. | Fit the original trawlable age counts at fraction 0.71, with separate logistic curves and a shared baseline q. | No duplicate derived composition or unresolved-scale biomass index is added. The q prior is omitted, an important identifiability limitation. |
| Biology and outputs | Annual RV weights and maturity; only terminal Model 2 numerical population outputs recovered. | Retain RV weights and maturity; compare terminal abundance and approximate mature biomass. | Fishery weights and spawning timing are unavailable. A single source year cannot establish trend agreement or historical uncertainty. |

Package-default initialization is used. No aligned official age-state estimates are available for a retry. The source model itself reports weak q information without its prior; convergence is not assumed.
