translate <- function(source) {
  assessment_id <- source$assessment$assessment_id[[1L]]
  years <- 1980:2019
  ages <- 1:11
  surveys <- c(
    "NEFSC spring Albatross",
    "NEFSC spring Bigelow",
    "NEFSC fall Albatross",
    "NEFSC fall Bigelow"
  )

  obs <- .database_to_tam_obs(
    assessment_id,
    source$inputs,
    years = years,
    ages = ages,
    weight_survey = "",
    index_weight_source = "source",
    surveys = surveys,
    assumptions = source$assumptions
  )

  obs$maturity$spawn_time <- 0.25
  obs$index$q_key <- interaction(obs$index$survey, obs$index$age, drop = TRUE)

  list(
    data = obs,
    years = years,
    ages = ages,
    N_settings = list(process = "iid", init = "free"),
    R_settings = list(process = "iid", mu_form = ~ 1),
    F_settings = list(process = "cor_ar1", mu_form = ~ logistic(age), mean_ages = 6:9),
    M_settings = list(process = "off", mu_form = NULL, mu_supplied = ~ M_assumption),
    catch_settings = list(sd_form = ~ 1),
    index_settings = list(
      q_form = ~ 0 + q_key,
      sd_form = ~ 0,
      sd_supplied = ~ relative_sd
    )
  )
}

comparison <- function(source, spec) {
  comparison_outputs <- source$outputs
  comparison_aggregates <- c("abundance", "ssb")
  comparison_age_groups <- list(F = list(`6-9` = 6:9))
  comparison_definitions <- list(
    abundance = list(
      status = "matched",
      definition = "Total January 1 abundance summed over ages 1-11+.",
      reason = "Both series use the same model ages; the source total is the sum of fitted marginal N-at-age estimates."
    ),
    recruitment = list(
      status = "matched",
      definition = "January 1 abundance at age 1 in the same calendar year.",
      reason = "The source model represents recruitment at age 1."
    ),
    F_bar = list(
      status = "matched",
      definition = "N-weighted mean F over ages 6-9, calculated from source and tinyAM F-at-age.",
      reason = "The source-reported Fbar is the arithmetic mean over ages 6-9; the dashboard compares a common N-weighted definition instead and retains native Fbar separately."
    ),
    M = list(
      status = "approximate",
      definition = "Fixed M input at age, checked against the source value of 0.3 per year.",
      reason = "The same source value is supplied to tinyAM; this checks input mapping and is not an estimated fit comparison."
    ),
    M_bar = list(
      status = "approximate",
      definition = "N-weighted mean of the fixed M input over ages 1-11+.",
      reason = "The same source value is supplied to tinyAM; this checks input mapping and is not an estimated fit comparison."
    ),
    ssb = list(
      status = "matched",
      definition = "Spawning biomass at 0.25 of the year using the source maturity and stock-weight inputs.",
      reason = "The source and tinyAM use the same annual timing and biological inputs."
    )
  )
  list(
    comparison_outputs = comparison_outputs,
    comparison_aggregates = comparison_aggregates,
    comparison_age_groups = comparison_age_groups,
    comparison_definitions = comparison_definitions
  )
}
