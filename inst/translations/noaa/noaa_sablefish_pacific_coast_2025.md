### US Pacific coast sablefish, NOAA 2025

The Stock Synthesis base assessment models the sexes separately. The
translation pools them at ages 0–30+ over 1983–2024. Stock weights average
the two sexes. January spawning biomass uses female mature weight and a
female fraction of 0.5. The baseline weight schedule applies before 2003.

**Removals.** Trawl, hook-and-line and pot each have separate retained and
dead-discard catches. Reported biomass scales joint age and sex samples.
Unsampled years retain missing catch at age. The total yield panel includes
all reported removals, even in years without an age sample. The likelihood
uses reconstructed numbers at age.

**Population model.** Both models allow recruitment deviations. The
official model calculates survival from fishing and natural mortality.
We also allow independent cohort deviations to represent unexplained
variation in apparent survival after pooling sexes. We use exponential
initialization and a common natural mortality rate.

**Mortality.** The official model bounds natural mortality between 0.04
and 0.13 per year. Our Gaussian effect on log mortality has mean −2.63062
and SD 0.19036. This places about 0.1% of the prior probability below
0.04 while allowing values outside the official bounds.
Fleet-specific AR(1) effects represent annual fishing intensity.
Selectivity changes in 2002 for fixed gear and in 2011 and 2019 for discards.

| Survey | Years with usable age samples | Effective catchability |
|---|---|---|
| Early Triennial | 1983, 1989, 1992 | Levels at ages 0, 1–3, 4 and 5+ |
| Late Triennial | 1995, 2004 | Double logistic with an 8+ plateau |
| NWFSC Slope | 1998–2002 | Logistic rise through age 4 with a shift through 6+ |
| WCGBTS | 2003–2024 except 2020 | Ordered levels at ages 0, 2+ and 1 |

The source estimates survey biomass and age composition separately. The
translation fits age indices at midyear with a lognormal SD for each
survey. It omits ageing error and within-year dependence. We sum official
numbers across sexes and older ages, and weight fishing mortality by
abundance after summing fleet rates.
