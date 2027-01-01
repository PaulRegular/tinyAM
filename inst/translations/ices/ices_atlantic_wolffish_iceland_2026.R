translate <- function(source) {
  years <- 1998:2025
  ages <- 4:16
  inputs <- source$inputs
  relative <- inputs$type == "index" & inputs$measure == "numbers_at_age"
  inputs$transformation[relative] <- paste("Uncalibrated age-specific index retained without rescaling; source unit:",
    inputs$unit[relative])
  inputs$unit[relative] <- "native survey index"
  obs <- .database_to_tam_obs(source$assessment$assessment_id, inputs,
    years = years, ages = ages, assumptions = source$assumptions)

  N_settings <- list(process = "iid", init = "latent")
  R_settings <- list(process = "rw", init = "latent")
  F_settings <- list(process = "rw", age_breaks = c(4:15, 17), mean_ages = 10:15)
  M_settings <- list(process = "off", mu_form = NULL, mu_supplied = ~M_assumption)
  catch_settings <- list(sd_form = ~1)
  index_settings <- list(q_form = ~0 + q_key, sd_form = ~0 + survey)

  list(
    data = obs, years = years, ages = ages,
    N_settings = N_settings, R_settings = R_settings,
    F_settings = F_settings, M_settings = M_settings,
    catch_settings = catch_settings, index_settings = index_settings
  )
}

comparison <- function(source, spec) {
  comparison_aggregates <- c("abundance", "ssb")
  comparison_definitions <- list(ssb = list(
    status = "approximate",
    definition = "Common-definition mature biomass: source N with shared stock weights and female maturity ogives over ages 4–16+.",
    reason = "The separate official SSB-weight surface, sex convention and spawning-time definition are not fully recoverable; this is not a direct comparison with native female SSB."))
  list(
    comparison_aggregates = comparison_aggregates,
    comparison_definitions = comparison_definitions
  )
}
