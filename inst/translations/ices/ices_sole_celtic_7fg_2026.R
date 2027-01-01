translate <- function(source) {
  years <- 1971:2025
  ages <- 1:10
  assessment_id <- source$assessment$assessment_id[[1L]]

  inputs <- source$inputs
  inputs$value <- suppressWarnings(as.numeric(as.character(inputs$value)))
  excluded_catch <- inputs$type == "catch" & inputs$measure == "numbers_at_age" &
    inputs$age %in% c("1", "2") & inputs$year < 2004
  excluded_index <- inputs$type == "index" & inputs$measure == "numbers_at_age" &
    !(inputs$age %in% as.character(1:5))
  inputs <- inputs[!excluded_catch & !excluded_index, , drop = FALSE]

  obs <- .database_to_tam_obs(
    assessment_id,
    inputs,
    years = years,
    ages = ages,
    surveys = "UK(E&W)-BTS-Q3",
    sampling_times = c("UK(E&W)-BTS-Q3" = 0.625),
    assumptions = source$assumptions
  )
  obs$index$q_key <- factor(as.character(obs$index$age), levels = as.character(ages))

  list(
    data = obs,
    years = years,
    ages = ages,
    N_settings = list(process = "iid", init = "latent"),
    R_settings = list(process = "rw", init = "latent"),
    F_settings = list(process = "cor_rw", mu_form = NULL, age_breaks = c(1:8, 11), mean_ages = 3:8),
    M_settings = list(process = "off", mu_form = NULL, mu_supplied = ~M_assumption),
    catch_settings = list(sd_form = ~ factor(age <= 2)),
    index_settings = list(q_form = ~0 + q_key, sd_form = ~1)
  )
}

comparison <- function(source, spec) {
  comparison_outputs <- source$outputs
  comparison_aggregates <- c("abundance", "biomass", "ssb", "F_bar")
  comparison_definitions <- list(
    abundance = list(
      status = "matched",
      definition = "Sum of official N-at-age over ages 1-10+; no uncertainty is available for this derived total.",
      reason = "The source N-at-age table covers the full modeled age range; total abundance is derived from those reported values."
    ),
    biomass = list(
      status = "approximate",
      definition = "Total biomass across ages 1-10+ using the reported stock weights.",
      reason = "The report does not make the timing and full total-biomass calculation explicit."
    ),
    ssb = list(
      status = "approximate",
      definition = "Mature biomass across ages 1-10+ using the reported weights and maturity.",
      reason = "The source's exact spawning-time convention is not established; tinyAM uses its start-of-year default."
    ),
    recruitment = list(
      status = "matched",
      definition = "Age-1 abundance in the same calendar year, in thousands of fish.",
      reason = "Age and units match; the process and initial-state treatments differ."
    ),
    F_bar = list(
      status = "matched",
      definition = "Population-weighted mean F over ages 3-8, using each model's own numbers at age.",
      reason = "Recomputed from official N and F at age. The published Fbar is retained separately."
    ),
    M = list(
      status = "approximate",
      definition = "Fixed natural mortality input of 0.1 per year at all modeled ages.",
      reason = "This checks the supplied assumption; it is not a comparison of independently estimated M."
    )
  )
  list(
    comparison_outputs = comparison_outputs,
    comparison_aggregates = comparison_aggregates,
    comparison_definitions = comparison_definitions
  )
}
