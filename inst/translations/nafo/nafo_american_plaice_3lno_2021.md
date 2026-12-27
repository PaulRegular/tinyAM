### NAFO Divisions 3LNO American plaice: preliminary translation of the historical 2021 ADAPT assessment

| Component | Official assessment | tinyAM representation | Reason for difference |
|---|---|---|---|
| Assessment period | The 2026 record is interim monitoring, not a full assessment. The separate 2021 ADAPT run supplies detailed age-specific inputs through 2020. | Fit the historical 2021 ADAPT input series, 1960–2020, ages 5–15+. | The current monitoring record is not used as if it contained fitted population states. |
| Catch | Commercial numbers-at-age, treated as exact. | Direct positive catch-at-age with a fixed log-scale SD of 0.01. | tinyAM requires a finite observation SD; this is a tight approximation to exact catch, not a source error estimate. |
| Indices and q | Canadian spring, Canadian autumn and EU-Spain spring age-specific indices; q is survey- and age-specific. | Retain all three series, with survey-age q and fixed log-residual SD of 1. | Timing values 0.38 and 0.84 are seasonal midpoints from the Canadian survey date ranges; 0.38 approximates the EU spring series. Zero indices are omitted. |
| N, recruitment and F | ADAPT population estimates through 2020; terminal survivor parameters for 2021. Historical absolute estimates were considered unreliable. | Deterministic cohort survival, age-5 recruitment random walk, and age-specific F random walk. As specified on p. 6, the oldest true age (14) and the 15+ group share F. Surveys end at age 14. | tinyAM does not reproduce ADAPT. No historical N/F surface is available to compare or use for a source-based retry. |
| M and biology | M=0.2 per year, except 0.53 in 1989–1996; stock weights and maturity are annual. | Use the recorded year-age M surface and original stock weights/maturity. | Fixed M agreement is by construction, not evidence of estimated-M performance. |
| Outputs | SAIO digitized the ADAPT base run in Figures 19–20 and Figure 3 of the [companion report](https://www.nafo.int/Portals/0/PDFs/sc/2021/scr21-025.pdf#page=14). | Compare January SSB, age-5 recruitment and total abundance at ages 5+. | Read the trends cautiously. The total abundance axis is in millions of fish despite the thousands label. The published mean for ages 9–14 cannot supply abundance weights for the common F comparison. |

Surveys stop at age 14. Fitting a separate fishing mortality for the
15+ group led to implausibly high initial abundance even though numerical
checks passed. Sharing fishing mortality with age 14 follows the ADAPT
constraint. Interpret the trends cautiously because NAFO considers
absolute stock size unreliable.
