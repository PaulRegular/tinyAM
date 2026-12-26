translate <- function(source) {
  years <- 1980:2025
  ages <- 1:8
  survey <- "Irish Sea Acoustic Survey (ISAS; AC(7.aN))"

  obs <- .database_to_tam_obs(
    source$assessment$assessment_id,
    source$inputs,
    years = years,
    ages = ages,
    surveys = survey,
    sampling_times = stats::setNames(8 / 12, survey),
    assumptions = source$assumptions
  )
  obs$maturity$spawn_time <- 0.75
  obs$catch$sd_key <- factor(obs$catch$age == 1)
  obs$index$q_key <- factor(pmin(obs$index$age, 7))
  obs$index$sd_key <- factor(obs$index$age == 1)

  list(
    data = obs,
    years = years,
    ages = ages,
    N_settings = list(process = "iid", init = "exp"),
    R_settings = list(process = "rw", mu_form = NULL),
    F_settings = list(
      process = "cor_rw", mu_form = NULL,
      age_breaks = c(1:7, 9), mean_ages = 2:4
    ),
    M_settings = list(process = "off", mu_form = NULL, mu_supplied = ~M_assumption),
    catch_settings = list(sd_form = ~0 + sd_key),
    index_settings = list(cor_str = "ar1", q_form = ~0 + q_key, sd_form = ~0 + sd_key)
  )
}

comparison <- function(source, spec) {
  comparison_aggregates <- c("ssb", "biomass")
  comparison_definitions <- list(
    ssb = list(status = "approximate",
      definition = "September spawning biomass over ages 1–8+.",
      reason = "tinyAM applies 75% of both mortalities before spawning. SAM uses 90% of F and 75% of M."),
    biomass = list(status = "approximate", use_reported = TRUE,
      definition = "Reported total biomass against January N times stock weights.",
      reason = "ICES uses third-quarter stock weights. Exact biomass timing is uncertain.")
  )
  list(
    comparison_aggregates = comparison_aggregates,
    comparison_definitions = comparison_definitions
  )
}
