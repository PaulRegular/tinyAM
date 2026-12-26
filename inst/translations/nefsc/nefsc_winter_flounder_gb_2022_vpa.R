translate <- function(source) {
  assessment_id <- source$assessment$assessment_id[[1L]]
  years <- 1982:2021
  ages <- 1:7
  surveys <- c("NEFSC spring", "DFO spring", "NEFSC fall")

  obs <- .database_to_tam_obs(
    assessment_id,
    source$inputs,
    years = years,
    ages = ages,
    weight_survey = "",
    surveys = surveys,
    assumptions = source$assumptions
  )
  obs$index <- obs$index[is.finite(obs$index$obs) & obs$index$obs > 0, , drop = FALSE]
  obs$index$q_key <- interaction(obs$index$survey, obs$index$age, drop = TRUE)

  list(
    data = obs,
    years = years,
    ages = ages,
    R_settings = list(process = "rw", init = "free"),
    N_settings = list(process = "off", init = "free"),
    F_settings = list(process = "cor_rw", age_breaks = c(1:4, 8), mean_ages = 4:6),
    M_settings = list(process = "off", mu_form = NULL, mu_supplied = ~ M_assumption),
    catch_settings = list(sd_form = ~ I(age >= 4)),
    index_settings = list(q_form = ~ 0 + q_key, sd_form = ~ survey)
  )
}

comparison <- function(source, spec) {
  comparison_aggregates <- "ssb"
  comparison_age_groups <- list(F = list(`4-6` = 4:6))
  comparison_definitions <- list(
    ssb = list(
      status = "approximate",
      definition = "Annual SSB calculated from tinyAM abundance, the source maturity and stock-weight surfaces, and tinyAM spawning timing.",
      reason = "The VPA file contains MFSPAWN = 0.25 0.25, but its two values are not explained. The source and tinyAM spawning calculations cannot be confirmed as equivalent."
    ),
    recruitment = list(
      status = "matched",
      definition = "Age-1 abundance in the same calendar year.",
      reason = "Both reports identify recruitment at age 1."
    ),
    F_bar = list(
      status = "approximate",
      definition = "Fishing mortality over ages 4-6.",
      reason = "The official report gives fully selected F for ages 4-6 but does not provide numerical F-at-age; a common population-weighted definition cannot be reconstructed."
    )
  )
  list(
    comparison_aggregates = comparison_aggregates,
    comparison_age_groups = comparison_age_groups,
    comparison_definitions = comparison_definitions
  )
}
