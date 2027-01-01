### Acadian redfish: preliminary comparison with the Official 2025 WHAM assessment

| Component | Official assessment | tinyAM representation | Reason for difference |
|---|------|------|------|
| Years and ages | 1963–2024; ages 1–26+. Catch age compositions begin in 1969 and are absent in many later years. | Fit 1969–2024 at the same ages. | Earlier aggregate catches cannot supply missing age shares. Later unsampled catch-age years remain missing; no age shares are interpolated. |
| N | Deterministic cohort survival, AR1 recruitment about a mean, equilibrium initial abundance. | Deterministic survival and AR1 recruitment about an estimated mean; exponential initial abundance. | The source estimates a separate equilibrium F for initial ages; tinyAM uses first-year mortality. |
| F | A single annual F level and static selectivity; ages 9+ fixed fully selected. | Separable fixed year effects and age groups 1–8 and 9+. | Relative age coefficients are not constrained to be below the terminal level. No additional F process is imposed. |
| M | Fixed at 0.05 per year for all ages. | Same supplied M. | Fixed-M agreement is by construction. |
| Catch | Biomass totals plus logistic-normal AR1 age compositions. | Reconstruct numbers using matched totals, number shares and the original static catch weights in composition years. | The aggregate/composition dependence and likelihood weights are not reproduced; totals from years without compositions do not become invented catch-at-age. |
| Index | Spring and fall number indices, separate number compositions, native multipliers unspecified. | Multiply each total by its own age proportions; retain native scale and timing 3.5/12 and 9.5/12. | Derived ages share a total. Independent age errors with survey SDs approximate the native aggregate/composition likelihood; aggregate CVs are not treated as per-age SDs. |
| q | Fall selectivity fixed at ages 4+; spring at ages 7+. | Retain those q plateaus with separate younger-age groups. | Younger relative q coefficients remain unconstrained. |
| Biology and SSB | Static catch, spawning and January weight schedules; SSB at fraction 0.4. | Use January weights and maturity with spawning fraction 0.4. | Common-definition SSB is approximate because tinyAM uses one weight surface; native source SSB uses separate spawning weights. |

Source observations and outputs are never substituted for missing catch compositions.
