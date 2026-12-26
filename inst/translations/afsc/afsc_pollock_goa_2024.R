# Gulf of Alaska pollock, AFSC 2024 (Model 23d).
translate <- function(source) {
  ## Observations ----
  assessment_id <- source$assessment$assessment_id[[1]]
  years <- 1970:2024
  ages <- 1:10
  surveys <- c(
    "Shelikof winter acoustic",
    "NMFS bottom trawl",
    "ADF&G crab/groundfish trawl",
    "Summer acoustic"
  )

  catch_numbers <- .translation_measure(source$inputs, "catch", "numbers_at_age")
  if (!nrow(catch_numbers) || !setequal(catch_numbers$age, 1:15)) {
    cli::cli_abort("GOA pollock needs the published catch numbers for ages 1-15.")
  }
  translation_inputs <- source$inputs[
    !(source$inputs$type == "catch" & source$inputs$measure == "proportion_at_age"), ,
    drop = FALSE
  ]

  obs <- .database_to_tam_obs(
    assessment_id,
    translation_inputs,
    years = years,
    ages = ages,
    weight_survey = "",
    index_weight_source = "source",
    maturity_multiplier = 0.5,
    surveys = surveys,
    assumptions = source$assumptions
  )

  # Omit the pooled Shelikof ages 1-3 index.
  shelikof <- obs$index$survey == "Shelikof winter acoustic"
  obs$index <- obs$index[!(shelikof & obs$index$age == 3), , drop = FALSE]

  ## Time-varying catchability ----
  environmental <- .translation_measure(source$inputs, "covariate", "environmental_covariate")
  environmental_years <- as.integer(environmental$year)
  environmental_values <- as.numeric(environmental$value)
  obs$pop_covariates$environmental_effect <- environmental_values[
    match(obs$pop_covariates$year, environmental_years)
  ]
  # Model 23d fixes the measurement SD on the native environmental scale.
  obs$pop_covariates$environmental_effect_sd <- ifelse(
    is.na(obs$pop_covariates$environmental_effect), NA_real_, 0.02
  )

  # Gate the ADF&G random walk while retaining its full set of model years.
  adfg <- "ADF&G crab/groundfish trawl"
  obs$index$adfg_indicator <- as.numeric(obs$index$survey == adfg)

  ## Survey selectivity ----
  # Reverse age for descending acoustic selectivity. The trawl curves rise with age.
  acoustic <- obs$index$survey %in% c("Shelikof winter acoustic", "Summer acoustic")
  obs$index$sel_age <- ifelse(
    acoustic, min(ages) + max(ages) - obs$index$age, obs$index$age
  )
  obs$index$survey_type <- ifelse(acoustic, "acoustic", "trawl")

  ## Arguments for fit_tam() ----
  list(
    data = obs, years = years, ages = ages,
    N_settings = list(process = "off", init = "exp"),
    R_settings = list(process = "iid", mu_form = ~ 1, sd = 1.3),
    F_settings = list(process = "cor_ar1", mu_form = ~ logistic(age), mean_ages = 3:10),
    M_settings = list(process = "off", mu_form = NULL, mu_supplied = ~ M_assumption, mean_ages = 3:10),
    catch_settings = list(sd_form = ~ 1),
    covariate_settings = list(environmental_effect = list(process = "ar1", mean = 0)),
    index_settings = list(
      q_form = ~ 0 + survey + logistic(sel_age, by = survey_type) +
        for_survey("Shelikof winter acoustic", ~ 0 + environmental_effect) +
        rw(year, by = adfg_indicator),
      q_link = "logit",
      sd_form = ~ 0 + survey,
      sd_supplied = ~ relative_sd
    )
  )
}

# Use reported totals and catch weights for the yield comparison.
comparison <- function(source, spec) {
  catch_weights <- .translation_measure(source$inputs, "catch_weight", "weight_at_age")
  catch_totals <- .translation_measure(source$inputs, "catch", "total_biomass")
  catch_reporting <- list(
    weights = data.frame(
      year = catch_weights$year, age = catch_weights$age,
      weight = mapply(.translation_weight_to_kg, catch_weights$value, catch_weights$unit)
    ),
    totals = data.frame(
      year = catch_totals$year,
      yield = mapply(.translation_biomass_to_kg, catch_totals$value, catch_totals$unit)
    )
  )
  list(catch_reporting = catch_reporting)
}
