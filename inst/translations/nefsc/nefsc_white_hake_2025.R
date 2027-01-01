translate <- function(source) {
  assessment_id <- source$assessment$assessment_id[[1L]]
  years <- 1963:2024
  ages <- 1:9
  surveys <- c(
    "NEFSC spring bottom trawl survey",
    "NEFSC fall bottom trawl survey",
    "ASMFC shrimp trawl survey",
    "NEFSC spring bottom longline survey",
    "NEFSC fall bottom longline survey"
  )

  obs <- .database_to_tam_obs(
    assessment_id,
    source$inputs,
    years = years,
    ages = ages,
    surveys = surveys,
    assumptions = source$assumptions
  )

  obs$maturity$spawn_time <- 0.25
  obs$index$q_key <- interaction(obs$index$survey, obs$index$age, drop = TRUE)
  q_has_positive_obs <- stats::ave(
    is.finite(obs$index$obs) & obs$index$obs > 0,
    obs$index$q_key,
    FUN = any
  )
  obs$index <- droplevels(obs$index[q_has_positive_obs, , drop = FALSE])

  list(
    data = obs, years = years, ages = ages,
    N_settings = list(process = "off", init = "exp"),
    R_settings = list(process = "iid", mu_form = ~ 1),
    F_settings = list(
      process = "cor_ar1", mu_form = ~ 0 + factor(age), mean_ages = 6:9
    ),
    M_settings = list(
      process = "off", mu_form = NULL, mu_supplied = ~ M_assumption
    ),
    catch_settings = list(sd_form = ~ 1),
    index_settings = list(q_form = ~ 0 + q_key, sd_form = ~ survey)
  )
}

comparison <- function(source, spec) {
  comparison_outputs <- source$outputs
  comparison_aggregates <- "ssb"
  comparison_definitions <- list(
    ssb = list(
      status = "matched",
      definition = "Annual SSB at 0.25 of the year.",
      reason = "The source weights, maturity, fixed M, and spawning time are used; population estimates and likelihoods differ."
    ),
    recruitment = list(
      status = "matched",
      definition = "Age-1 abundance in the same calendar year.",
      reason = "Both series report recruitment at age 1; tinyAM uses a different stock-recruit and process formulation."
    ),
    F_bar = list(
      status = "non_equivalent",
      definition = "Source arithmetic Fbar over ages 6-9+; tinyAM reports an abundance-weighted mean.",
      reason = "Official F-at-age and N-at-age were not recovered, so the two averaging definitions cannot be reconciled."
    ),
    M = list(
      status = "matched",
      definition = "Fixed source M input at ages 1-9+.",
      reason = "This checks the fixed input mapping and is not an estimated-M comparison."
    )
  )
  list(
    comparison_outputs = comparison_outputs,
    comparison_aggregates = comparison_aggregates,
    comparison_definitions = comparison_definitions
  )
}
