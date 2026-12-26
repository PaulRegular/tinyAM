translate <- function(source) {
  years <- 1969:2025
  ages <- 1:10

  obs <- .database_to_tam_obs(
    source$assessment$assessment_id[[1L]],
    source$inputs,
    years = years,
    ages = ages,
    surveys = character(),
    assumptions = source$assumptions
  )

  list(
    data = obs,
    years = years,
    ages = ages,
    N_settings = list(process = "iid", init = "exp"),
    R_settings = list(process = "iid", mu_form = ~ bh(ssb)),
    F_settings = list(
      process = "cor_rw", mu_form = NULL,
      mean_ages = 5:10
    ),
    M_settings = list(
      process = "off", mu_form = NULL,
      mu_supplied = ~M_assumption
    ),
    catch_settings = list(sd_form = ~1),
    index_settings = list(q_form = ~0, sd_form = ~0)
  )
}

comparison <- function(source, spec) {
  comparison_outputs <- source$outputs
  comparison_aggregates <- "ssb"
  comparison_definitions <- list(
    N = list(
      status = "approximate",
      definition = "Numbers at age, with age 10 as 10+",
      reason = "The source and tinyAM use the same age groups, but differ in population and observation processes."
    ),
    F = list(
      status = "approximate",
      definition = "Annual fishing mortality at age, with age 10 as 10+",
      reason = "The source selectivity and fishing-mortality structure are simplified in tinyAM."
    ),
    M = list(
      status = "matched",
      definition = "Fixed source natural mortality supplied to tinyAM",
      reason = "M is fixed at 0.28 per year in the source assessment; agreement is by construction, not an estimated comparison."
    ),
    recruitment = list(
      status = "approximate",
      definition = "Age-1 abundance in the same calendar year",
      reason = "The reported age definition matches, while recruitment and population processes differ."
    ),
    abundance = list(
      status = "approximate",
      definition = "Sum of numbers at ages 1-10+",
      reason = "The source total is derived from N-at-age; population processes differ."
    ),
    ssb = list(
      status = "approximate",
      definition = "Beginning-of-year spawning biomass using shared source weights and maturity",
      reason = "The comparison uses a common definition derived from source N-at-age because tinyAM does not separately apply the source F- and M-before-spawning fractions."
    ),
    biomass = list(
      status = "approximate",
      definition = "Total biomass from N-at-age and shared source weights",
      reason = "The common-definition source value is derived from source N-at-age and the same weight surface used by tinyAM."
    )
  )
  list(
    comparison_outputs = comparison_outputs,
    comparison_aggregates = comparison_aggregates,
    comparison_definitions = comparison_definitions
  )
}
