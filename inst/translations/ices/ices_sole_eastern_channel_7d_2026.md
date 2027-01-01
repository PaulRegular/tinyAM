### Eastern English Channel common sole: 2026 ICES SAM assessment

| Component | Official assessment | tinyAM representation | Main difference |
|---|---|---|---|
| Years and ages | 1982–2025; ages 1–11+, with age 11 as the plus group. | Fit the same years and ages. | The source model grid is retained. |
| N and recruitment | SAM uses an IID log-N process and random-walk recruitment. | Use an IID N process, random-walk recruitment, and integrated initial states. | All older ages share one survival SD. |
| F and M | SAM uses a random-walk F process with some adjacent ages sharing states; M is fixed at 0.1 per year. | Use independent F random walks for ages 1–5 and pairs 6–7, 8–9 and 10–11. Supply M=0.1. | The age-state sharing is retained. |
| Catch | Combined catch-at-age, with catch SDs shared for age 1, age 2, and ages 3–11. | Retain the combined series and the same three SD groups. | The one zero catch observation is omitted by tinyAM's lognormal likelihood. |
| Indices and q | UK BTS ages 1–6, UK YFS age 1, and French YFS age 1. BTS ages 1–3 from 2010 onward and all 2022 BTS values are excluded; BTS q is shared for ages 5–6. | Fit the same retained observations and q sharing. Use survey-specific SD groups, with BTS SDs for age 1, age 2, and ages 3–6. | A single 0.625 timing represents the reported 0.5–0.75 window. Estimate AR(1) age correlation for BTS alone. |
| Commercial indices | Three commercial LPUE series are fitted as aggregate fishable-stock-biomass indices. | Retain these source inputs but do not fit them. | tinyAM's age-structured index likelihood cannot represent this aggregate likelihood. |
| Biology and outputs | Annual stock weights, maturity by age, fixed M, and start-of-year mature biomass. | Use source biology and compare SSB, N-at-age, F-at-age, recruitment, abundance, and biomass. | Age-specific N, F, and derived SSB have no uncertainty estimates. The SSB-at-age comparison is calculated from N × weight × maturity because the published 2021–2025 values appear misaligned. |

The UK BTS survey uses a shared error SD for ages 3–6, following Table 17.13 and the SAM configuration. Table 17.15 reports different SDs within that group. The discrepancy remains unresolved.

We retain the reported index scale because its units are uncertain. The source report reconstructs stock weights for 1982–2003. We retain the published total spawning biomass and recalculate its age components because the 2021–2025 entries in Table 17.19 do not sum to the published totals.
