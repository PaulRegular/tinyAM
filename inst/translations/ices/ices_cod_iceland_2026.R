translate <- function(source) {
  years <- 1955:2026
  ages <- 3:14
  surveys <- c("IS-SMB", "IS-SMH")
  obs <- .database_to_tam_obs(
    source$assessment$assessment_id,
    source$inputs,
    years = years,
    ages = ages,
    surveys = surveys,
    sampling_times = c("IS-SMB" = 0.2, "IS-SMH" = 0.8),
    exclude_index_years = list("IS-SMH" = 2011L),
    assumptions = source$assumptions
  )
  obs$index <- obs$index[!(obs$index$survey == "IS-SMH" & obs$index$age > 13), , drop = FALSE]
  obs$index$q_key <- interaction(obs$index$survey, obs$index$age, drop = TRUE, lex.order = TRUE)
  obs$index$sd_block <- factor(obs$index$survey)

  list(
    data = obs,
    years = years,
    ages = ages,
    N_settings = list(process = "off", init = "exp"),
    R_settings = list(process = "rw", mu_form = NULL),
    F_settings = list(process = "cor_rw", mu_form = NULL, mean_ages = 5:10),
    M_settings = list(process = "off", mu_form = NULL, mu_supplied = ~M_assumption),
    catch_settings = list(sd_form = ~1),
    index_settings = list(cor_str = "ar1", q_form = ~0 + q_key, sd_form = ~0 + sd_block)
  )
}

comparison <- function(source, spec) {
  comparison_outputs <- source$outputs
  comparison_aggregates <- c("abundance", "ssb")
  comparison_definitions <- list(
    abundance = list(
      status = "matched",
      definition = "Total abundance across ages 3-14 in thousand fish.",
      reason = "The reference series is derived from official N-at-age over the same ages as the tinyAM fit."
    ),
    ssb = list(
      status = "approximate",
      definition = "Mature biomass from fitted N, stock weights and maturity over ages 3-14.",
      reason = "tinyAM cannot use the separate spawning-weight surface or the source pre-spawning mortality fractions."
    ),
    recruitment = list(
      status = "approximate",
      definition = "Age-3 recruitment in thousand fish.",
      reason = "The assessment reports age-3 recruitment, but its cohort-migration and recruitment parameterization is not reproduced."
    ),
    F = list(
      status = "approximate",
      definition = "Annual F-at-age for ages 3-14.",
      reason = "A temporal random walk does not reproduce the source selectivity periods or exact covariance structure."
    ),
    M = list(
      status = "matched",
      definition = "Fixed M = 0.2 per year.",
      reason = "The same fixed age-specific M is supplied to tinyAM."
    )
  )
  list(
    comparison_outputs = comparison_outputs,
    comparison_aggregates = comparison_aggregates,
    comparison_definitions = comparison_definitions
  )
}
