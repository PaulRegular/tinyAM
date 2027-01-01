### Celtic Sea whiting: preliminary comparison with the Official 2026 assessment

| Component | Official assessment | tinyAM representation | Reason for difference |
|---|------|------|------|
| Years and ages | 1999–2025; ages 0–7+. | The same historical grid; no 2026 forecasts are fitted. | No source years or ages are removed. |
| N | SAM cohort dynamics; exact current configuration unavailable. | IID survival deviations, random-walk recruitment and integrated first-year states. | Initial densities are omitted. The production variance configuration is unavailable. |
| F | The framework shares F for ages 6+ and correlates age increments. | A correlated random walk with one state for ages 6–7+. | The structure follows framework evidence, not a recovered 2026 parameter file. |
| M | Fixed production values 1.22, 0.86, 0.65, 0.50, 0.43, 0.40, 0.38, 0.36. | Supply the same age vector. | No earlier annex vector is substituted. |
| Catch | Reported total numbers; early older-age discards were estimated by SAM. | Retain those reported counts with one estimated lognormal SD. | Composition and aggregate catch likelihoods and unknown landings fractions are not reproduced. |
| Index | VAST Q4 density ages 0–2; a separate commercial biomass/LPUE index. | Fit VAST at an explicit Q4 midpoint 0.875; share q and SD across ages 1–2. | The commercial biomass index has no matching age composition and is omitted. No/km² is converted to thousand fish/km², preserving its area denominator. |
| Biology | Annual January stock weights and fixed production maturity. | Retain these inputs; report common-definition beginning-year mature biomass. | Spawning timing is unresolved, so native SSB equivalence is not claimed. |

No missing observations or likelihood weights are manufactured.
