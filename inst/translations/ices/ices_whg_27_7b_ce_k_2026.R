translate <- function(source) {
  years <- 1999:2025
  ages <- 0:7
  survey <- "Combined FR-EVHOE and IE-IGFS VAST recruitment survey"
  inputs <- source$inputs
  density <- inputs$type == "index" & inputs$survey %in% survey
  inputs$transformation[density] <- "No/km2 relabelled fish per km2 without changing numerical values."
  inputs$unit[density] <- "fish per km2"
  obs <- .database_to_tam_obs(source$assessment$assessment_id, inputs,
    years = years, ages = ages, surveys = survey,
    sampling_times = stats::setNames(0.875, survey), assumptions = source$assumptions)
  obs$index$q_group <- factor(ifelse(obs$index$age == 0, "age0", "ages1_2"))
  obs$index$sd_group <- obs$index$q_group

  N_settings <- list(process = "iid", init = "latent")
  R_settings <- list(process = "rw", init = "latent")
  F_settings <- list(process = "cor_rw", mu_form = NULL,
    age_breaks = c(0:6, 8), mean_ages = 2:5)
  M_settings <- list(process = "off", mu_form = NULL, mu_supplied = ~M_assumption)
  catch_settings <- list(sd_form = ~1)
  index_settings <- list(q_form = ~0 + q_group, sd_form = ~0 + sd_group)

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
    definition = "Source N with shared January weights and production maturity over ages 0–7+.",
    reason = "The production spawning fractions were not recovered; this is common-definition beginning-year mature biomass."))
  list(
    comparison_aggregates = comparison_aggregates,
    comparison_definitions = comparison_definitions
  )
}
