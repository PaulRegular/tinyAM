### Gulf of Alaska Pacific ocean perch: preliminary comparison with Official Model 20.1

| Component | Official assessment | tinyAM representation | Reason for difference |
|---|------|------|------|
| Coverage | 1961–2023, population ages 2–29+; observed age bins end at 25+. | 1990–2023, model ages 2–25+ with older source biology retained. | Only years with matched age compositions supply reconstructed observations. The first catch-composition year is 1990. |
| N and recruitment | Deterministic survival with penalized recruitment deviations and equilibrium initial ages. | Deterministic survival, IID recruitment about a mean and estimated initial abundance at each older age. | Initial mortality and recruitment penalty details differ. |
| F and q | Parametric selectivity, with changing fishery blocks and survey selectivity. | Static logistic F and q curves with a common annual random walk in log F. | Annual log F is regularized in years without compositions. Time-varying selectivity and source shape restrictions are simplified. |
| M | One estimated constant with a lognormal prior. | Estimate one constant with the source mprior of 0.0614 and cvmprior of 0.1 approximated as the log-scale SD. | No reported M estimate is silently fixed as an input. |
| Catch and index | Biomass totals, age compositions with age-error matrices and sample weights, and fishery length data. | Reconstruct number-at-age only where totals, number compositions and matching weights overlap. Static fishery weights apply to the annual catch stream. | Independent lognormal age errors omit age error, shared-total dependence, source sample weights and length likelihoods. Using the age-25 weight for the observed 25+ bin is approximate. |
| Survey timing | Native prediction is q times beginning-year N, selectivity and weights, without within-year survival. | Use effective fraction 0. | This follows the source equation, not the calendar date of the trawl survey. |
| Biology | Model weights in g/fish; estimated female maturity with a 0.5 female fraction. | Convert weights to kg and use the reported maturity ogive as a fixed plug-in, multiplied by 0.5. | Maturity uncertainty is not propagated. Supporting survey and fishery weights are used only for the corresponding conversions. |
| SSB | Beginning-year SSB through 2022, survival to one-third year in 2023. | Common-definition beginning-year mature biomass. | Native SSB is retained separately; equivalence is not claimed. |

Annual biomass, SSB and recruitment use the historical Model 20.1 point estimates in bio_rec_f.csv. The Table 9.8 posterior medians and executive summaries remain in SAIO. No observations are derived from fitted N or F.
