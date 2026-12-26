translate <- function(source) {
  years <- 2002:2024
  ages <- 1:9
  survey <- "Celtic Sea Pelagic Ecosystem Survey (CSHAS)"
  inputs <- source$inputs
  annual <- function(type, measure) {
    x <- inputs[inputs$type == type & inputs$measure == measure &
      inputs$year %in% years & inputs$age %in% ages, ]
    if (any(x$year_basis != "model_year") || anyDuplicated(paste(x$year, x$age))) {
      cli::cli_abort("Celtic herring requires unique April–March model-year age rows.")
    }
    data.frame(year = x$year, age = x$age, obs = x$value)
  }
  # Integer labels retain the source April–March origin; no calendar-year shift.
  catch <- annual("catch", "numbers_at_age")
  catch$unit <- "thousand fish"
  index <- annual("index", "numbers_at_age")
  index <- index[!index$year %in% c(2004, 2017, 2024), ]
  index$survey <- survey
  index$samp_time <- 0.5
  index$unit <- "thousand fish"
  index$q_group <- factor(ifelse(index$age %in% 3:5, "ages3_5", as.character(index$age)))
  weight <- annual("weight", "weight_at_age")
  weight$unit <- "kg"
  grid <- expand.grid(year = years, age = ages)
  fixed <- function(type, measure) {
    x <- inputs[inputs$type == type & inputs$measure == measure & is.na(inputs$year), ]
    if (anyDuplicated(x$age) || !setequal(x$age, ages)) {
      cli::cli_abort("Celtic herring requires the complete published static age vector.")
    }
    x$value[match(grid$age, x$age)]
  }
  maturity <- transform(grid, obs = fixed("maturity", "maturity_at_age"))
  pop_covariates <- transform(grid, M_assumption = fixed("M", "natural_mortality_at_age"))
  catch$F_age <- factor(pmin(catch$age, 3))
  obs <- list(catch = catch, index = index, weight = weight, maturity = maturity,
    pop_covariates = pop_covariates)
  attr(obs, "translation") <- list(year_basis = "model_year", year_origin = "1 April",
    notes = "Source numbers are already thousand fish and weights kg/fish. Published values retained, including the unresolved 2019 age-2 index conflict.")

  N_settings <- list(process = "off", init = "free")
  R_settings <- list(process = "iid", mu_form = ~1)
  F_settings <- list(process = "off", mu_form = ~F_age + factor(year), mean_ages = 2:5)
  M_settings <- list(process = "off", mu_form = NULL, mu_supplied = ~M_assumption)
  catch_settings <- list(sd_form = ~1)
  index_settings <- list(q_form = ~0 + q_group, sd_form = ~1)

  list(
    data = obs, years = years, ages = ages,
    N_settings = N_settings, R_settings = R_settings,
    F_settings = F_settings, M_settings = M_settings,
    catch_settings = catch_settings, index_settings = index_settings
  )
}

comparison <- function(source, spec) {
  comparison_aggregates <- "ssb"
  comparison_definitions <- list(ssb = list(status = "approximate",
    definition = "Reported native SSB compared with April-origin mature biomass using published spawning weights.",
    reason = "Exact spawning survival fractions are unavailable; one weight surface cannot represent distinct within-year biological schedules."))
  list(
    comparison_aggregates = comparison_aggregates,
    comparison_definitions = comparison_definitions
  )
}
