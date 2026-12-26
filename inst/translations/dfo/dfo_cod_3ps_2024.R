translate <- function(source) {
  years <- 1959:2024
  ages <- 2:14
  surveys <- c(
    "DFO RV Spring", "ERHAPS", "GEAC",
    "Sentinel Gillnet", "Sentinel Line-trawl"
  )
  sampling_times <- c(
    "DFO RV Spring" = 0.25,
    "ERHAPS" = 0.17,
    "GEAC" = 0.875,
    "Sentinel Gillnet" = 0.5,
    "Sentinel Line-trawl" = 0.5
  )

  obs <- .database_to_tam_obs(
    source$assessment$assessment_id,
    source$inputs,
    years = years,
    ages = ages,
    sampling_times = sampling_times,
    surveys = surveys,
    assumptions = source$assumptions
  )

  condition <- source$inputs[
    source$inputs$type == "covariate" &
      source$inputs$measure == "condition_index_for_mortality",
    c("year", "value"), drop = FALSE
  ]
  condition$year <- as.integer(condition$year)
  if (!identical(sort(condition$year), years) || anyDuplicated(condition$year)) {
    cli::cli_abort("The annual fish-condition index must contain one value for every modeled year.")
  }
  obs$pop_covariates$M_condition <- condition$value[
    match(obs$pop_covariates$year, condition$year)
  ]
  obs$pop_covariates$M_condition_age_2_5 <- ifelse(
    obs$pop_covariates$age <= 5,
    obs$pop_covariates$M_condition,
    0
  )
  obs$pop_covariates$M_condition_age_6_plus <- ifelse(
    obs$pop_covariates$age >= 6,
    obs$pop_covariates$M_condition,
    0
  )
  N_settings <- list(process = "iid", init = "exp")
  R_settings <- list(process = "rw", mu_form = NULL)
  F_settings <- list(process = "cor_rw", mu_form = NULL, mean_ages = 5:8)
  M_settings <- list(
    process = "off",
    mu_form = ~ 0 + factor(age) + M_condition_age_2_5 + M_condition_age_6_plus,
    mu_supplied = NULL,
    mean_ages = 5:8
  )
  catch_settings <- list(sd_form = ~1)
  index_settings <- list(q_form = ~ 0 + q_key, sd_form = ~ 0 + survey)

  list(
    data = obs,
    years = years,
    ages = ages,
    N_settings = N_settings,
    R_settings = R_settings,
    F_settings = F_settings,
    M_settings = M_settings,
    catch_settings = catch_settings,
    index_settings = index_settings
  )
}

comparison <- function(source, spec) {
  comparison_outputs <- source$outputs[
    source$outputs$year %in% 2020:2024, , drop = FALSE
  ]
  comparison_aggregates <- "ssb"
  comparison_definitions <- list(
    ssb = list(
      status = "approximate",
      definition = "Reported annual SSB, ages 2-14+",
      reason = "The modeled ages and original maturity and stock weights are retained, but population dynamics and spawning calculation details are simplified."
    ),
    recruitment = list(
      status = "approximate",
      definition = "Age-2 abundance in the same calendar year",
      reason = "Both estimates refer to age 2; recruitment and state-process assumptions differ."
    )
  )
  list(
    comparison_outputs = comparison_outputs,
    comparison_aggregates = comparison_aggregates,
    comparison_definitions = comparison_definitions
  )
}
