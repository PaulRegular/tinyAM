# Eastern Bering Sea yellowfin sole, AFSC 2024, Model 23.0.
.comparison_years <- 1982:2023

translate <- function(source) {
  years <- 1975:2023
  ages <- 1:20
  inputs <- source$inputs

  compositions <- inputs[inputs$measure == "proportion_at_age" &
    inputs$sex %in% c("female", "male") & inputs$year %in% years &
    (inputs$type == "catch" | inputs$year %in% .comparison_years), ]
  observations <- .translation_female_biomass_observations(
    inputs, compositions,
    weight_unit = "g",
    index_time = 0.5,
    notes = "Translation only: female component of total biomass times joint-sex age proportions divided by their sex-specific weighted mean. Both sexes enter the denominator; male observations are then omitted."
  )
  biology <- inputs[inputs$sex == "female" & inputs$type %in% c("weight", "maturity", "M"), ]

  obs <- .database_to_tam_obs(
    source$assessment$assessment_id,
    rbind(observations, biology),
    years = years,
    ages = ages,
    assumptions = source$assumptions
  )
  obs$maturity$spawn_time <- 4 / 12
  for (name in c("temperature", "start_date", "interaction")) {
    z <- inputs[inputs$type == "covariate" & inputs$observation_id == name, ]
    obs$index[[name]] <- (z$value - mean(z$value))[match(obs$index$year, z$year)]
  }
  obs$index$log_sd <- .afsc_survey_log_sd(inputs, obs$index$year)
  obs$index$q_age <- pmin(obs$index$age, 17)
  obs$catch$sel_age <- pmin(obs$catch$age, 17)
  obs$catch$era <- cut(obs$catch$year, c(1975, 1985, 1990, 2008, 2024), right = FALSE)
  obs$catch$band <- cut(obs$catch$age, c(0, 6, 16, 20))

  list(
    data = obs, years = years, ages = ages,
    N_settings = list(process = "off", init = "free"),
    R_settings = list(process = "iid", mu_form = ~ 1),
    F_settings = list(
      process = "off", mu_form = ~ factor(year) + logistic(sel_age, by = era),
      age_breaks = c(1:17, 21), mean_ages = 2:20
    ),
    M_settings = list(process = "off", mu_form = NULL, mu_supplied = ~ M_assumption),
    catch_settings = list(sd_form = ~ 0 + band, cor_str = "ar1"),
    index_settings = list(q_form = ~ temperature + start_date + interaction + logistic(q_age),
      sd_form = ~ 0 + factor(age), sd_supplied = ~ log_sd)
  )
}

comparison <- function(source, spec) {
  # Preserve the paired years and ages used in the paper while fitting the
  # earlier sex-specific catches and modeling recruitment at age 1.

  comparison_outputs <- source$outputs[source$outputs$sex == "female" &
    source$outputs$year %in% .comparison_years, ]
  ssb_age <- comparison_outputs[comparison_outputs$measure == "numbers_at_age", ]
  biology <- .afsc_sole_biology(source$inputs, comparison_outputs, ssb_age)
  ssb_age$value <- ssb_age$value * 1e6 * biology$weight / 1000 *
    biology$maturity * exp(-(.12 + biology$F) * 4 / 12)
  ssb_age <- .afsc_mature_biomass(ssb_age,
    "Female May 1 mature biomass from native sex-specific N/F, original weights and maturity, fixed female M. Billion fish times grams times 1000 gives tonnes. No uncertainty reconstructed.")
  comparison_outputs <- rbind(comparison_outputs, ssb_age)
  comparison_definitions <- list(
    N = list(status = "matched", definition = "Female begin-year abundance at age",
             reason = "Both series represent females."),
    abundance = list(status = "matched", ages = 2:20,
                     definition = "Female abundance at ages 2–20+",
                     reason = "Sum of January numbers at age over the common age range."),
    recruitment = list(status = "matched", ages = 2L,
                       definition = "Female age-2 entry in the same calendar year",
                       reason = "Both models recruit at age 1. The comparison uses female N at age 2 from each model."),
    ssb = list(status = "approximate", ages = 2:20,
               definition = "Female May 1 SSB at ages 2–20+",
               reason = "Calculated from rounded official state reports without covariance.")
  )

  list(
    comparison_outputs = comparison_outputs,
    comparison_definitions = comparison_definitions
  )
}
