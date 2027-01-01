# Haddock in 4X5Y, DFO 2016.
translate <- function(source) {
  years <- 1985:2015
  ages <- 1:11

  obs <- .database_to_tam_obs(
    source$assessment$assessment_id,
    source$inputs,
    years = years,
    ages = ages,
    weight_survey = "",
    sampling_times = c("DFO Summer RV" = 0.5),
    assumptions = source$assumptions
  )

  # The RV survey observes ages 1–10 only.
  obs$index <- obs$index[
    obs$index$year %in% years & obs$index$age <= 10,
    , drop = FALSE
  ]
  obs$index$q_age <- factor(obs$index$age, levels = 1:10)

  list(
    data = obs, years = years, ages = ages,
    R_settings = list(process = "rw", init = "free"),
    N_settings = list(process = "off", init = "exp"),
    F_settings = list(process = "cor_ar1", mu_form = ~ 0 + factor(age), mean_ages = 6:10),
    M_settings = list(process = "off", mu_form = NULL, mu_supplied = ~ M_assumption),
    catch_settings = list(sd_form = ~ 1),
    index_settings = list(q_form = ~ 0 + q_age, sd_form = ~ 1)
  )
}

comparison <- function(source, spec) {
  comparison_outputs <- source$outputs
  comparison_aggregates <- "ssb"
  comparison_definitions <- list(
    ssb = list(
      status = "approximate",
      definition = "Age-4+ biomass from the VPA compared with tinyAM SSB using the framework's static spawning weights and maturity.",
      reason = "The source reports annual age-4+ biomass, while tinyAM uses time-invariant per-recruit biological values because annual stock weights are unavailable."
    ),
    recruitment = list(
      status = "approximate",
      definition = "Age-1 abundance in the same calendar year.",
      reason = "Recruitment age matches, but tinyAM's initial-state and process assumptions differ from the VPA."
    )
  )
  list(
    comparison_outputs = comparison_outputs,
    comparison_aggregates = comparison_aggregates,
    comparison_definitions = comparison_definitions
  )
}
