translate <- function(source) {
  years <- 1992:2025
  ages <- 6:19
  surveys <- c("Ecosystem survey", "Winter bottom trawl")

  inputs <- source$inputs
  keep <- (
    inputs$type == "catch" &
      inputs$measure == "numbers_at_age" &
      inputs$fleet == "All fisheries (source total)"
  ) | (
    inputs$type == "index" &
      inputs$measure == "numbers_at_age" &
      inputs$survey %in% surveys
  ) | (
    inputs$type == "weight" &
      inputs$measure == "weight_at_age" &
      inputs$age %in% ages
  ) | (
    inputs$type == "maturity" &
      inputs$measure == "maturity_at_age" &
      inputs$age %in% ages
  ) | (
    inputs$type == "M" &
      inputs$measure == "natural_mortality_at_age" &
      inputs$age %in% ages
  )
  inputs <- inputs[!is.na(keep) & keep, , drop = FALSE]

  sampling_times <- c(
    "Ecosystem survey" = 0.75,
    "Winter bottom trawl" = 0.12
  )
  obs <- .database_to_tam_obs(
    source$assessment$assessment_id,
    inputs,
    years = years,
    ages = ages,
    sampling_times = sampling_times,
    surveys = surveys,
    assumptions = source$assumptions
  )
  obs$maturity$spawn_time <- 0

  obs$index$age_centered <- obs$index$age - 10
  index_settings <- list(
    q_form = ~ 0 + survey + survey:age_centered + survey:I(age_centered^2),
    sd_form = ~ 0 + survey
  )

  list(
    data = obs,
    years = years,
    ages = ages,
    N_settings = list(process = "off", init = "free"),
    R_settings = list(process = "ar1", mu_form = ~ 1),
    F_settings = list(process = "cor_ar1", mu_form = ~ 0 + factor(age), mean_ages = 12:18),
    M_settings = list(process = "off", mu_form = NULL, mu_supplied = ~ I(0.05)),
    catch_settings = list(sd_form = ~ 1),
    index_settings = index_settings
  )
}

comparison <- function(source, spec) {
  years <- spec$years
  ages <- spec$ages
  inputs <- source$inputs
  source_outputs <- source$outputs
  source_outputs <- source_outputs[
    !(source_outputs$measure == "fishing_mortality_at_age" &
        !is.na(source_outputs$fleet)),
    , drop = FALSE
  ]
  n_age <- source_outputs[
    source_outputs$measure == "numbers_at_age" &
      source_outputs$year %in% years &
      source_outputs$age %in% ages,
    , drop = FALSE
  ]
  stock_weight <- inputs[
    inputs$type == "weight" & inputs$measure == "weight_at_age",
    c("age", "value"),
    drop = FALSE
  ]
  maturity <- inputs[
    inputs$type == "maturity" & inputs$measure == "maturity_at_age",
    c("age", "value"),
    drop = FALSE
  ]
  ssb_at_age <- n_age
  ssb_at_age$value <- n_age$value *
    stock_weight$value[match(n_age$age, stock_weight$age)] *
    maturity$value[match(n_age$age, maturity$age)]
  ssb_at_age$type <- "biomass"
  ssb_at_age$measure <- "mature_biomass_at_age"
  ssb_at_age$unit <- "tonnes"
  ssb_at_age$se <- ssb_at_age$lwr <- ssb_at_age$upr <- NA_real_
  ssb_at_age$source_type <- "derived_source_output"
  ssb_at_age$source_reference <- paste(
    source$assessment$assessment_url,
    "Chapter 6, Tables 6.12, 6.14, 6.20a"
  )
  ssb_at_age$notes <- paste(
    "Common-definition SSB contribution from reported age-6+ N, fixed stock",
    "weights and model-input maturity. The 19+ group uses its published mean",
    "weight and maturity; the source's hidden older-age detail is unavailable."
  )
  comparison_outputs <- rbind(source_outputs, ssb_at_age)
  comparison_aggregates <- "ssb"
  comparison_definitions <- list(
    N = list(
      status = "approximate",
      definition = "Beginning-of-year abundance at ages 6-19+",
      reason = "The source models age-2 recruitment and explicit older cohorts; tinyAM starts at age 6 and treats entry to that age range as its recruitment state."
    ),
    F = list(
      status = "approximate",
      definition = "Total source F at ages 6-19+",
      reason = "The source separates demersal and pelagic fishing; tinyAM fits their reported total F with one aggregate fishery."
    ),
    F_bar = list(
      status = "approximate",
      definition = "N-weighted F over ages 12-18",
      reason = "The source reports Fbar over ages 12-18; tinyAM uses the same ages but estimates an aggregate-fishery F surface."
    ),
    ssb = list(
      status = "approximate",
      definition = "Common-definition SSB over ages 6-19+",
      reason = "Ages below 6 are immature in the framework. Published age-6+ biology is used; the 19+ group's hidden age structure causes small differences from native aggregate SSB."
    ),
    recruitment = list(
      status = "non_equivalent",
      definition = "Official age-2 recruitment is outside the fitted age range",
      reason = "The youngest tinyAM state is age 6 and is not labelled as biological age-2 recruitment."
    ),
    abundance = list(
      status = "non_equivalent",
      definition = "Total stock abundance includes ages below 6",
      reason = "The tinyAM model only represents ages 6-19+."
    ),
    biomass = list(
      status = "non_equivalent",
      definition = "Total stock biomass includes ages below 6",
      reason = "The tinyAM model only represents ages 6-19+."
    ),
    M = list(
      status = "matched",
      definition = "Fixed input M = 0.05 per year",
      reason = "This is an input consistency check, not an estimated-mortality comparison."
    )
  )
  list(
    comparison_outputs = comparison_outputs,
    comparison_aggregates = comparison_aggregates,
    comparison_definitions = comparison_definitions
  )
}
