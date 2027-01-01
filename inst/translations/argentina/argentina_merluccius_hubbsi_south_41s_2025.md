### Southern Argentine hake, south of 41 degrees S: INIDEP 2025 assessment

| Component | Official assessment | tinyAM representation | Reason for difference |
|---|---|---|---|
| Years and ages | 1986-2024; ages 1-6 and 7+. | Same years and age groups. | 2025 values are preliminary projections and are outside the fitted historical period. |
| Catch | Estimated catch numbers-at-age combine reported catch, discards and bycatch across sources. | One aggregate catch series using the reported numbers-at-age. | Fleet-specific age catches and the source composition likelihood are not reproduced. |
| Survey | Winter global-survey numbers-at-age in selected years; other inputs include juvenile indices, reproductive biomass indices and CPUE. | Winter global-survey numbers-at-age only. | Aggregate or age-2 indices are omitted because they do not provide the same age-specific observation series. |
| Biology and timing | Fixed M = 0.3 per year; population weights at 1 January and 1 July; source maturity schedule. | Fixed source M and maturity; the 1 July weight vector is used for the annual model. Survey timing is set to 0.5. | tinyAM uses one annual weight surface; the report describes the survey as winter but gives no precise sampling fraction. |
| Processes | Statistical catch-at-age model with source recruitment and fleet-specific fishing mortality. | IID recruitment, an RW process on log F with independent increments across ages, and no additional N process. | tinyAM does not reproduce the source model's recruitment, selectivity and fleet structure. |
| Outputs | Annual N-at-age, biomass, spawning biomass, recruitment and a scalar F summary are reported. | Compare N-at-age, total biomass, SSB and recruitment. | Age-specific F is unavailable. The source spawning_biomass field is mapped to SSB for the dashboard. |

Both models fix natural mortality at 0.3 per year. Agreement in M therefore
checks the input. The fit provides no independent estimate of M.
