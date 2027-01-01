# Bering Sea and Aleutian Islands Atka mackerel, AMAK Model 16.0b.
translate <- function(source) {
  years <- 1990:2023
  ages <- 2:11
  obs <- .database_to_tam_obs(
    source$assessment$assessment_id, source$inputs,
    years = years, ages = ages, maturity_multiplier = 0.5,
    assumptions = source$assumptions
  )
  obs$maturity$spawn_time <- 7 / 12

  # The curated fit shares catchability from age 7 to stabilize estimates.
  obs$index$q_age <- pmin(obs$index$age, 7)
  obs$index$q_block <- factor(obs$index$q_age)

  # The report supplies rounded aggregate survey CVs. Convert CV to lognormal SD
  # and retain annual ratios while estimating one multiplier for all age observations.
  # These SDs do not capture the original age-composition covariance or effective N.
  cv <- source$inputs[
    source$inputs$type == "index" &
      source$inputs$measure == "relative_standard_error" &
      source$inputs$survey == "AI_bottom_trawl", , drop = FALSE
  ]
  if (anyDuplicated(paste(cv$year, cv$survey))) {
    cli::cli_abort("Atka survey has duplicate annual CV observations.")
  }
  cv_row <- match(
    paste(obs$index$year, obs$index$survey),
    paste(cv$year, cv$survey)
  )
  if (anyNA(cv_row) ||
      any(!is.finite(cv$value[cv_row]) | cv$value[cv_row] <= 0)) {
    cli::cli_abort("Atka survey CVs do not cover the reconstructed index years.")
  }
  obs$index$relative_sd <- sqrt(log1p(cv$value[cv_row]^2))
  obs$index$sd_multiplier <- 1

  list(
    data = obs, years = years, ages = ages,
    N_settings = list(process = "off", init = "free"),
    R_settings = list(process = "iid", mu_form = ~ 1),
    F_settings = list(process = "cor_ar1", mu_form = ~ logistic(age)),
    M_settings = list(
      process = "off", mu_form = NULL,
      mu_supplied = ~ M_assumption
    ),
    catch_settings = list(sd_form = ~ 1),
    index_settings = list(
      q_form = ~ 1 + mono(q_block),
      q_link = "log",
      sd_form = ~ 0 + sd_multiplier,
      sd_supplied = ~ relative_sd
    )
  )
}

comparison <- function(source, spec) {
  ssb_age <- source$outputs[source$outputs$measure == "numbers_at_age", ]
  weights <- source$inputs[
    source$inputs$type == "weight" & is.na(source$inputs$survey),
  ]
  maturity <- source$inputs[source$inputs$type == "maturity", ]
  f <- source$outputs[
    source$outputs$measure == "fishing_mortality_at_age",
  ]
  f_match <- match(paste(ssb_age$year, ssb_age$age), paste(f$year, f$age))
  ssb_age$value <- ssb_age$value * 1000 *
    weights$value[match(ssb_age$age, weights$age)] *
    0.5 * maturity$value[match(ssb_age$age, maturity$age)] *
    exp(-(f$value[f_match] + 0.3) * 7 / 12)
  ssb_age <- .afsc_mature_biomass(ssb_age, paste(
    "Common-definition August 1 female biomass calculated from rounded",
    "official N and F, fixed M, population weights and maturity.",
    "No uncertainty reconstructed."
  ))
  comparison_outputs <- rbind(source$outputs, ssb_age)
  comparison_definitions <- list(
    ssb = list(
      status = "approximate",
      definition = "August 1 female SSB at modeled ages from rounded official N/F and recorded biology",
      reason = "Calculated at report precision; native age-1+ SSB and its intervals remain separate."
    )
  )

  list(
    comparison_outputs = comparison_outputs,
    comparison_definitions = comparison_definitions
  )
}
