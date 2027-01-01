translate <- function(source) {
  years <- 1995:2024
  ages <- 2:11

  obs <- .database_to_tam_obs(
    source$assessment$assessment_id,
    source$inputs,
    years = years,
    ages = ages,
    surveys = "Sentinel mobile",
    sampling_times = c("Sentinel mobile" = 0.54),
    assumptions = source$assumptions
  )

  obs$catch$F_age_block <- cut(
    obs$catch$age,
    breaks = c(1, 3, 5, 7, 9, 11),
    labels = c("2-3", "4-5", "6-7", "8-9", "10-11"),
    include.lowest = TRUE
  )
  obs$catch$F_period <- cut(
    obs$catch$year,
    breaks = c(1994, 1999, 2005, 2013, 2021, 2024),
    labels = c("1995-1999", "2000-2005", "2006-2013", "2014-2021", "2022-2024")
  )

  list(
    data = obs,
    years = years,
    ages = ages,
    N_settings = list(process = "off", init = "free"),
    R_settings = list(process = "ar1", mu_form = ~1),
    F_settings = list(
      process = "cor_ar1",
      mu_form = ~0 + F_age_block + F_period
    ),
    M_settings = list(
      process = "cor_ar1",
      mu_form = NULL,
      mu_supplied = ~M_assumption,
      age_breaks = c(4, 5, 6, 8, 10, 11),
      first_dev_year = 1995
    ),
    catch_settings = list(sd_form = ~1),
    index_settings = list(q_form = ~0 + q_key, sd_form = ~1)
  )
}

comparison <- function(source, spec) {
  years <- spec$years
  comparison_outputs <- source$outputs[
    source$outputs$year %in% years & source$outputs$measure != "Fbar" &
      (source$outputs$measure != "total_numbers" | source$outputs$age_group == "2+"),
    , drop = FALSE
  ]
  comparison_aggregates <- "ssb"
  comparison_definitions <- list(
    ssb = list(
      status = "approximate",
      definition = "Annual SSB, ages 2-11+",
      reason = "The population fit uses only the Sentinel mobile index and simplifies the source likelihoods and state structure."
    ),
    recruitment = list(
      status = "approximate",
      definition = "Age-2 abundance in the same calendar year",
      reason = "The source and tinyAM both report age-2 abundance, but use different recruitment and population-state formulations."
    )
  )
  list(
    comparison_outputs = comparison_outputs,
    comparison_aggregates = comparison_aggregates,
    comparison_definitions = comparison_definitions
  )
}
