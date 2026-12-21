# tinyAM capability gaps

## Current gaps

- **Catch and survey data.** The model fits numbers at age. It cannot directly
  fit totals, age or length compositions, or bounds on reported landings.
- **Age sampling.** Survey age groups must align with model ages.
  The model does not account for errors in assigning ages to fish.
- **Observation errors.** Within-year age correlations use a single AR(1)
  coefficient per series. Some assessments use age-specific correlations
  or supply covariance matrices across years.
- **Fishing mortality.** Changes in fishing mortality at age can reflect
  both fishing intensity and selectivity. The model has limited support
  for estimating how these two processes vary independently.
- **Population dynamics.** The model tracks one population annually.
  Separate sexes, substocks, seasonal dynamics and hockey-stick recruitment
  require simplification. The same fraction of annual fishing and natural
  mortality applies before spawning.
- **Prior information.** Gaussian effects on the log scale cannot reproduce
  all natural-scale priors or parameter bounds.

## Ranked development priorities

The ranking favours changes that preserve the most information across the
[41 assessment translations](snapshots/2026-12-19-manuscript/table_s1.csv)
while keeping the model simple.

1. Fit survey and catch totals in numbers or biomass, including years without age samples ([#35](https://github.com/PaulRegular/tinyAM/issues/35)).
2. Fit age compositions with their own sampling uncertainty, separately from totals.
3. Allow survey-specific age groups and apply ageing-error matrices before pooling ages.
4. Estimate annual fishing intensity separately from changes in selectivity.
5. Allow explicit priors on initial natural mortality and survey catchability.
6. Allow different fractions of fishing and natural mortality before spawning.
7. Fit length compositions and ages conditional on length.
8. Support age-specific error correlations and supplied covariance matrices.
