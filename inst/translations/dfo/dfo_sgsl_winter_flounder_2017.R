translate <- function(source) {
  years <- 1973:2016
  ages <- 2:12
  survey <- "September RV survey, offshore strata 415-439"
  inputs <- source$inputs
  inputs <- inputs[!(inputs$type %in% c("catch", "index") &
    inputs$measure != "numbers_at_age"), ]
  obs <- .database_to_tam_obs(source$assessment$assessment_id, inputs,
    years = years, ages = ages, surveys = survey,
    weight_survey = "September RV survey", assumptions = source$assumptions)
  obs$pop_covariates$M_group <- factor(ifelse(obs$pop_covariates$age <= 4, "ages2_4", "ages5_plus"))
  obs$pop_covariates$M_period <- factor(1973 + 5 * floor((obs$pop_covariates$year - 1973) / 5))
  obs$index$q_period <- factor(ifelse(obs$index$year <= 1984, "1973_1984", "1985_2016"))
  obs$catch$catch_log_sd <- ifelse(obs$catch$year == 1984, 2, 0.1)

  N_settings <- list(process = "off", init = "exp")
  R_settings <- list(process = "ar1", mu_form = ~1, phi = stats::plogis(-4))
  F_settings <- list(process = "off", mu_form = ~logistic(age) + factor(year), mean_ages = 5:12)
  M_settings <- list(process = "off", mu_form = ~0 + M_group:M_period, mu_supplied = NULL)
  catch_settings <- list(sd_form = ~0, sd_supplied = ~catch_log_sd)
  index_settings <- list(q_form = ~logistic(age, by = q_period), sd_form = ~1)

  list(
    data = obs, years = years, ages = ages,
    N_settings = N_settings, R_settings = R_settings,
    F_settings = F_settings, M_settings = M_settings,
    catch_settings = catch_settings, index_settings = index_settings
  )
}

comparison <- function(source, spec) {
  comparison_aggregates <- c("abundance", "ssb")
  comparison_definitions <- list(ssb = list(status = "approximate",
    definition = "Model 2 reported SSB compared with beginning-year mature biomass using RV-survey weights.",
    reason = "Native spawning fractions and fishery weight schedules are unavailable; only terminal 2016 source estimates are recovered."))
  list(
    comparison_aggregates = comparison_aggregates,
    comparison_definitions = comparison_definitions
  )
}
