translate <- function(source) {
  years <- 1968:2018
  ages <- 0:6
  assessment_id <- source$assessment$assessment_id[[1]]
  surveys <- c(
    "NIGFS-WIBTS-Q1 (G7144)",
    "NIGFS-WIBTS-Q4 (G7655)",
    "UK FSP (B7897)"
  )
  excluded_catch_years <- c(2003:2005, 2020)

  inputs <- source$inputs
  input_year <- suppressWarnings(as.integer(as.character(inputs$year)))
  excluded_catch <- inputs$type == "catch" &
    inputs$measure == "numbers_at_age" &
    input_year %in% excluded_catch_years
  inputs <- inputs[!excluded_catch, , drop = FALSE]

  obs <- .database_to_tam_obs(
    assessment_id,
    inputs,
    years = years,
    ages = ages,
    surveys = surveys,
    sampling_times = c(
      "NIGFS-WIBTS-Q1 (G7144)" = 0.125,
      "NIGFS-WIBTS-Q4 (G7655)" = 0.875,
      "UK FSP (B7897)" = 0.125
    ),
    assumptions = source$assumptions
  )

  obs$maturity$spawn_time <- 0
  obs$catch$f_age_group <- factor(
    ifelse(obs$catch$age >= 3, "age3_plus", paste0("age", obs$catch$age)),
    levels = c("age0", "age1", "age2", "age3_plus")
  )

  list(
    data = obs,
    years = years,
    ages = ages,
    N_settings = list(process = "iid", init = "exp"),
    R_settings = list(process = "rw"),
    F_settings = list(
      process = "cor_ar1",
      mu_form = ~ 0 + f_age_group,
      mean_ages = 2:4
    ),
    M_settings = list(process = "off", mu_form = NULL, mu_supplied = ~M_assumption),
    catch_settings = list(sd_form = ~1),
    index_settings = list(q_form = ~ 0 + q_key, sd_form = ~ 0 + survey)
  )
}

comparison <- function(source, spec) {
  comparison_aggregates <- "ssb"
  comparison_definitions <- list(
    ssb = list(
      status = "approximate",
      definition = "Official aggregate SSB compared with tinyAM beginning-of-year mature biomass at ages 0-6+.",
      reason = "The report does not specify the official SSB timing; tinyAM uses beginning-of-year biomass."
    ),
    recruitment = list(
      status = "approximate",
      definition = "Official and tinyAM recruitment at age 0 over 1968-2018.",
      reason = "The source point-estimate convention is not specified, and tinyAM uses a random-walk recruitment process rather than the source Beverton-Holt blocks."
    )
  )
  list(
    comparison_aggregates = comparison_aggregates,
    comparison_definitions = comparison_definitions
  )
}
