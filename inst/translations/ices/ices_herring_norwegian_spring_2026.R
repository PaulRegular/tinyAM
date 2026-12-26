translate <- function(source) {
  years <- 1988:2025
  ages <- 2:12
  inputs <- source$inputs
  maturity <- inputs$type == "maturity" & inputs$measure == "maturity_at_age"
  inputs$year[maturity] <- as.character(
    as.integer(inputs$year[maturity]) + as.integer(inputs$age[maturity])
  )
  inputs$year_basis[maturity] <- "calendar_year"
  natural_mortality <- inputs$type == "M" &
    inputs$measure == "natural_mortality_at_age"
  inputs <- inputs[!natural_mortality | as.integer(inputs$age) %in% ages, ]

  obs <- .database_to_tam_obs(
    source$assessment$assessment_id,
    inputs,
    years = years,
    ages = ages,
    surveys = c(
      "NASF_1988_2008", "NASF_2015_onward", "IESNS_Barents",
      "IESNS_Norwegian_Sea", "BESS"
    ),
    assumptions = source$assumptions
  )

  model_settings <- list(
    N_settings = list(process = "iid", init = "free"),
    F_settings = list(process = "rw", mu_form = NULL, mean_ages = 5:12),
    M_settings = list(
      process = "off", mu_form = NULL, mu_supplied = ~M_assumption
    ),
    catch_settings = list(sd_form = ~1),
    index_settings = list(q_form = ~0 + q_key, sd_form = ~0 + survey)
  )

  list(
    data = obs, years = years, ages = ages,
    R_settings = list(process = "rw", init = "free"),
    N_settings = model_settings$N_settings,
    F_settings = model_settings$F_settings,
    M_settings = model_settings$M_settings,
    catch_settings = model_settings$catch_settings,
    index_settings = model_settings$index_settings
  )
}
