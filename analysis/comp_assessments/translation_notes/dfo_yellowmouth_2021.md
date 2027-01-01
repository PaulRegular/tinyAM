# Yellowmouth Rockfish — translation notes

## Additional inherited translation context

Preserved from the [SAIO review at `e723863`](https://github.com/PaulRegular/saio/blob/e723863b83e12b2f9ca7142eb147d1ae082bdb98/discovery/source_reviews/dfo_yellowmouth_2021.md) during the 2026-11-03 content separation. These passages describe earlier analysis choices or checks; they were not refitted or revalidated as current recipes. Use the registered stock script and `translations.csv` for current settings and status.

This is a partial source record: it contains run-specific catch, index, biological, assumption and reference-point data, but does not reproduce the complete official likelihood inputs or output trajectories. An earlier review considered a later approximate translation using the aggregate index series and reconstructed biological surface. That possibility was not validated for the current batch.

## Preliminary fit using digitized observations

The [2021 assessment](https://waves-vagues.dfo-mpo.gc.ca/library-bibliotheque/41091449.pdf) shows observed age proportions as coloured bars in Figures F.3–F.11. The review in SAIO documents digitization and cross-checks against the observed means in Figure F.14. The 1990–2019 window starts with the first sustained period of fishery age samples and ends with the last sample. The 1979–80 pair is separated by a nine-year gap.

SAIO excludes marks indistinguishable from the zero line. Each visible sample must sum to 0.90–1.10 across both sexes and match its own annual biomass. This excludes Trawl+ in 1993, 2002 and 2017, Queen Charlotte Sound in 2015 and West Coast Haida Gwaii in 2016. Haida Gwaii also lacks a matching biomass input in 1997 and 2014. The translation uses 23 fishery years, eight Queen Charlotte Sound years and six West Coast Haida Gwaii years. The other surveys have at most three usable years each. They and the aggregate CPUE are omitted.

Multiply a female proportion by the matched total in kg and divide by the sum of proportion times midyear weight for every visible age and sex. The visible bars therefore represent the whole biomass. Small or occluded bars are missing, which can bias both the scale and the fitted age pattern. No blank is a measured zero. The two-sex sample supplies the female share directly. The translation fits these derived numbers with lognormal errors, dropping the survey composition downweighting, ageing error and covariance caused by a shared total.

Appendix E.4.1 defines age class a from a−1 to a. Use growth and weight coefficients from Tables D.2 and D.4 at a−0.5 for the conversion and a−1 for January female stock weight. Weight at mean length omits length variability. Female maturity is from Table D.6. Ages 30–60+ are grouped in the population model while retaining the older biological schedules.

The fit uses the middle fixed natural mortality rate of 0.05, an exponential initial age structure, deterministic cohort survival and IID log recruitment with the reported SD of 0.9. A logistic mean with correlated deviations approximates fishing mortality and survey-specific logistic curves approximate effective catchability. The comparison uses female January SSB from Figure F.27, a posterior median over five fixed-M runs with a central 90% interval. The fit cannot match the age-0 recruitment of both sexes or directly compare instantaneous F with exploitation rates.
