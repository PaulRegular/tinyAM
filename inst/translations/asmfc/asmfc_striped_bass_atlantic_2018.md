### Atlantic striped bass: 2018 SAW-66 recommended single-stock SCA

| Component | Official assessment | tinyAM representation | Main difference |
|---|---|---|---|
| Years and ages | 1982-2017 catch; indices are described from 1970, ages 1-15+. | Fit 1982-2017, ages 1-15, with age 15 as the plus group. | The report's numeric index tables begin in 1982; the earlier Maryland YOY and age-1 series are not numerically available in the published tables, and weights and catch begin in 1982. |
| Catch | Chesapeake Bay and Coast fleet totals with age proportions. | Reconstruct each fleet's catch-at-age from its own total and proportions, then pool the fleets. | tinyAM uses one catch series and one observation SD; the source fits fleet-specific F and selectivity and a separate catch-composition likelihood. |
| Indices | Eight age-composition surveys plus young-fish indices, with source CVs and composition effective sample sizes. MD SSN selectivity is fixed at one above age 3. | Convert totals and age compositions to age-specific lognormal indices. Link YOY to age 1 and age-1 indices to age 2. Estimate one MD SSN catchability for ages 4–15+. | Age 3 and other survey-age catchability estimates remain separate. The translation uses constant survey-specific log-SDs and omits the composition likelihood. The Table B10 “VA Age 1” label conflicts with Table B5.6's “NY Age-1” label. |
| N and recruitment | Deterministic cohort survival with annual age-1 recruitment deviations. | Free initial abundance at older ages and IID recruitment deviations. | The source sum constraint, recruitment bias correction and early index data are not represented. |
| F and M | Two fleets, annual F and time-blocked age selectivity; fixed age-specific M. | One pooled F random walk with correlated age increments and the fixed M schedule. | Fleet separation, selectivity functions and source observation weights are simplified. Fixed M is checked as an input, not as an estimated match. |
| Biology and SSB | January-1 weights, fixed female maturity, female proportions and separate female SSB weights. | Use January-1 weights and female maturity multiplied by the female fraction in tinyAM's single maturity surface. | SSB is approximate because tinyAM has one weight surface; source spawning weights and the full spawning-time calculation are not represented. |
| Outputs | N-at-age, total F-at-age, recruitment, total abundance and female SSB with natural-scale SE are reported. | Compare available N, F, recruitment, fixed M, approximate SSB and derived January-1 biomass. | Derived biomass has no uncertainty; source point estimates and available SSB uncertainty remain in the reference. |

The 2018 report recommends this single-stock model for management. The 2024 update is a separate assessment. The lognormal likelihood uses positive survey observations at age.

**Fleet pooling.** Trials with separate fleets were sensitive to starting
values. Even a converged fit greatly overestimated abundance at age 15+
and female spawning biomass. We retained the pooled catch series.
