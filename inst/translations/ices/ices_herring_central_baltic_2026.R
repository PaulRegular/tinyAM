translate <- function(source) {
  years <- 1974:2025
  ages <- 0:8

  mortality <- source$inputs[
    source$inputs$type == "M" &
      source$inputs$measure == "fixed_mortality_medium",
  ]
  mortality$measure <- "natural_mortality_at_age"
  inputs <- source$inputs[
    !(source$inputs$type == "M" & grepl("^fixed_mortality_", source$inputs$measure)),
  ]
  inputs <- rbind(inputs, mortality)
  inputs <- inputs[!(inputs$type == "index" & inputs$measure == "numbers_at_age" & inputs$age == 0), ]

  obs <- .database_to_tam_obs(
    source$assessment$assessment_id,
    inputs,
    years = years,
    ages = ages,
    surveys = "BIAS",
    sampling_times = c(BIAS = 0.8),
    assumptions = source$assumptions
  )
  obs$index$q_key <- factor(obs$index$age)

  settings <- list(
    N_settings = list(process = "off", init = "exp"),
    R_settings = list(process = "ar1", mu_form = ~ bh(ssb), sd = 0.5),
    F_settings = list(process = "cor_ar1", mu_form = ~ logistic(age), mean_ages = 3:6),
    M_settings = list(process = "off", mu_form = NULL, mu_supplied = ~M_assumption),
    catch_settings = list(sd_form = ~1),
    index_settings = list(q_form = ~0 + q_key, sd_form = ~1)
  )

  c(list(data = obs, years = years, ages = ages), settings)
}

comparison <- function(source, spec) {
  comparison_aggregates <- "ssb"
  comparison_definitions <- list(
    ssb = list(
      status = "approximate",
      definition = "Reported official aggregate SSB compared with tinyAM SSB over ages 0-8.",
      reason = "The official output is an ensemble across three M scenarios; tinyAM uses the medium fixed-M scenario. The source does not provide age-specific population outputs for a shared-biology recalculation."
    ),
    recruitment = list(
      status = "approximate",
      definition = "Age-0 recruitment in the same calendar year.",
      reason = "The age matches, but the official 2025 value is a stock-recruitment prediction and tinyAM uses a simplified Beverton-Holt AR1 process."
    ),
    M = list(
      status = "non_equivalent",
      definition = "Fixed medium-M scenario copied from the official input surface.",
      reason = "The official assessment reports an ensemble input assumption rather than estimated M outputs; matching values reflect reuse of the same input, not an independent fit comparison."
    ),
    F_bar = list(
      status = "non_equivalent",
      definition = "Official unweighted Fbar over ages 3-6 versus tinyAM abundance-weighted Fbar.",
      reason = "The official report does not provide age-specific F or N needed to construct a matching weighted mean."
    )
  )
  list(
    comparison_aggregates = comparison_aggregates,
    comparison_definitions = comparison_definitions
  )
}
