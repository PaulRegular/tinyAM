translate <- function(source) {
  years <- 1996:2025
  ages <- 3:12
  surveys <- c("Faroe Plateau spring groundfish survey (G1264)",
    "Faroe Plateau summer groundfish survey (G3284)")
  inputs <- source$inputs
  relative <- inputs$type == "index" & inputs$measure == "relative_abundance_index"
  inputs$transformation[relative] <- paste("Age-specific relative index retained without rescaling; source unit:",
    inputs$unit[relative])
  inputs$measure[relative] <- "numbers_at_age"
  inputs$unit[relative] <- "native survey index"
  obs <- .database_to_tam_obs(source$assessment$assessment_id, inputs,
    years = years, ages = ages, surveys = surveys,
    sampling_times = stats::setNames(c(2 / 12, 7.5 / 12), surveys),
    assumptions = source$assumptions)

  N_settings <- list(process = "iid", init = "free")
  R_settings <- list(process = "rw", mu_form = NULL)
  F_settings <- list(process = "rw", mu_form = NULL, mean_ages = 6:10)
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
  list(comparison_aggregates = comparison_aggregates)
}
