# Eastern Bering Sea pollock, AFSC 2024, Model 23.0.
translate <- function(source) {
  years <- 1964:2024
  ages <- 1:15
  surveys <- c(
    "NMFS bottom-trawl VAST",
    "NMFS acoustic-trawl",
    "NMFS acoustic-trawl age-1 index"
  )

  obs <- .database_to_tam_obs(
    source$assessment$assessment_id,
    source$inputs,
    years = years,
    ages = ages,
    weight_survey = "",
    index_weight_source = "source",
    maturity_reference_year = 1964,
    maturity_multiplier = 0.5,
    surveys = surveys,
    assumptions = source$assumptions
  )

  # Match rounded zeros in the report. Only positive catches enter the likelihood.
  obs$catch$obs[obs$catch$obs < 0.02] <- 0

  obs$maturity$spawn_time <- 0.25

  # Include age 1 in the acoustic survey. The excluded 2024 value stays absent.
  obs$index$survey[
    obs$index$survey == "NMFS acoustic-trawl age-1 index"
  ] <- "NMFS acoustic-trawl"

  list(
    data = obs, years = years, ages = ages,
    N_settings = list(process = "off", init = "exp"),
    R_settings = list(process = "rw", init = "free"),
    F_settings = list(process = "cor_rw", mu_form = NULL),
    M_settings = list(process = "off", mu_form = NULL, mu_supplied = ~ M_assumption),
    catch_settings = list(sd_form = ~ 1),
    index_settings = list(
      q_form = ~ 0 + survey + logistic(age, by = survey),
      sd_form = ~ 0 + survey
    )
  )
}

comparison <- function(source, spec) {
  comparison_age_groups <- list(N = list(`10+` = 10:15), B = list(`3+` = 3:15))

  comparison_aggregates <- "ssb"

  comparison_definitions <- list(ssb = list(
    status = "matched",
    definition = "Female SSB at year fraction 0.25, ages 1-15, using stock weights and 0.5-scaled maturity",
    reason = ""
  ))

  list(
    comparison_age_groups = comparison_age_groups,
    comparison_aggregates = comparison_aggregates,
    comparison_definitions = comparison_definitions
  )
}
