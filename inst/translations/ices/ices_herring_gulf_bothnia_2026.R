translate <- function(source) {
  years <- 1980:2025
  ages <- 1:15
  survey <- "BIAS acoustic survey"

  model_inputs <- source$inputs[
    !(source$inputs$type == "catch" & source$inputs$measure == "numbers_at_age"),
  ]
  stock_weights <- model_inputs[
    model_inputs$type == "catch_weight" & model_inputs$measure == "weight_at_age",
  ]
  stock_weights$type <- "weight"
  stock_weights$notes <- paste(
    stock_weights$notes,
    "Used as a proxy stock-weight surface because no separate stock-weight series was recovered."
  )
  model_inputs <- rbind(model_inputs, stock_weights)

  obs <- .database_to_tam_obs(
    source$assessment$assessment_id,
    model_inputs,
    years = years,
    ages = ages,
    surveys = survey,
    sampling_times = c("BIAS acoustic survey" = 0.75),
    assumptions = source$assumptions
  )
  obs$maturity$spawn_time <- 0

  settings <- list(
    N_settings = list(process = "off", init = "free"),
    R_settings = list(process = "rw", mu_form = NULL),
    F_settings = list(process = "cor_ar1", mu_form = ~logistic(age), mean_ages = 3:7),
    M_settings = list(process = "off", mu_form = NULL, mu_supplied = ~M_assumption),
    catch_settings = list(sd_form = ~1),
    index_settings = list(q_form = ~0 + q_block, sd_form = ~1)
  )

  c(list(data = obs, years = years, ages = ages), settings)
}

comparison <- function(source, spec) {
  comparison_aggregates <- "ssb"
  comparison_definitions <- list(
    ssb = list(
      status = "approximate",
      definition = "Published ICES aggregate SSB compared with tinyAM SSB over 1980-2025.",
      reason = "tinyAM begins at age 1, uses catch weight as a proxy for stock weight, and applies start-of-year spawning biomass because the exact source spawning-time settings and age-specific official biomass outputs were not recovered."
    ),
    recruitment = list(
      status = "non_equivalent",
      definition = "ICES recruitment is age 0; the tinyAM model begins at age 1.",
      reason = "Catch compositions begin at age 1 and official N-at-age is unavailable to align recruitment definitions."
    ),
    M = list(
      status = "non_equivalent",
      definition = "The fixed 2021 benchmark M input is reused in tinyAM; this is not an estimated-output comparison.",
      reason = "Any numerical match is by construction because tinyAM uses the same fixed source assumption."
    ),
    F_bar = list(
      status = "non_equivalent",
      definition = "ICES Fbar is the unweighted mean over ages 3-7; tinyAM Fbar is abundance-weighted over ages 3-7.",
      reason = "The report does not provide age-specific official F and N needed for a like-for-like comparison."
    ),
    M_bar = list(
      status = "non_equivalent",
      definition = "The ICES assessment uses fixed M from the 2021 benchmark; tinyAM applies the same fixed input.",
      reason = "Input consistency is not an independent comparison of estimated M."
    )
  )
  list(
    comparison_aggregates = comparison_aggregates,
    comparison_definitions = comparison_definitions
  )
}
