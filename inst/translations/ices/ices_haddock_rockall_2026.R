translate <- function(source) {
  years <- 1991:2025
  ages <- 1:8

  obs <- .database_to_tam_obs(
    source$assessment$assessment_id,
    source$inputs,
    years = years,
    ages = ages,
    surveys = c("Rockall pt1", "Modelled Q3"),
    sampling_times = c("Rockall pt1" = 0.725, "Modelled Q3" = 0.75),
    assumptions = source$assumptions
  )

  # 2026 TAF model_sam.assessment.R sets q keys 0, 1, 2, 3, 3, 3, 3, 3.
  obs$index$q_age_group <- ifelse(obs$index$age >= 4, "4-8", as.character(obs$index$age))
  obs$index$q_key <- interaction(
    obs$index$survey, obs$index$q_age_group,
    drop = TRUE, sep = "."
  )
  obs$index$q_power_group <- with(obs$index, ifelse(
    survey == "Modelled Q3", ifelse(age == 1, "age1", "ages2_8"), NA_character_
  ))
  obs$index$relative_sd <- 1
  q3_cv <- source$inputs[
    source$inputs$type == "index" &
      source$inputs$survey == "Modelled Q3" &
      source$inputs$measure == "relative_standard_error", , drop = FALSE
  ]
  # The TAF script downweights the 2022 and 2023 cohorts using age-specific maxima.
  cohort <- q3_cv$year - q3_cv$age
  adjust <- cohort %in% 2022:2023 & q3_cv$year %in% 2023:2025
  max_cv <- stats::ave(q3_cv$value, q3_cv$age, FUN = max)
  q3_cv$value[adjust] <- max_cv[adjust]
  q3_key <- paste(q3_cv$year, q3_cv$age, sep = "\034")
  obs_q3 <- obs$index$survey == "Modelled Q3"
  obs_key <- paste(obs$index$year[obs_q3], obs$index$age[obs_q3], sep = "\034")
  cv_index <- match(obs_key, q3_key)
  if (anyNA(cv_index)) cli::cli_abort("Modelled Q3 indices need matching published CVs.")
  obs$index$relative_sd[obs_q3] <- sqrt(log1p(q3_cv$value[cv_index]^2))

  list(
    data = obs,
    years = years,
    ages = ages,
    N_settings = list(process = "iid", init = "latent", sd_form = ~1),
    R_settings = list(process = "rw", init = "latent"),
    F_settings = list(
      process = "cor_rw", mu_form = NULL, age_breaks = c(1:6, 9), mean_ages = 2:5
    ),
    M_settings = list(process = "off", mu_form = NULL, mu_supplied = ~M_assumption),
    catch_settings = list(sd_form = ~ factor(year >= 2011)),
    index_settings = list(
      q_form = ~0 + q_key + q_power(N, by = q_power_group),
      sd_form = ~0 + survey,
      sd_supplied = ~relative_sd
    )
  )
}

comparison <- function(source, spec) {
  years <- spec$years
  comparison_outputs <- source$outputs[
    source$outputs$year >= min(years) & source$outputs$year <= max(years), , drop = FALSE
  ]
  comparison_aggregates <- "ssb"
  comparison_definitions <- list(
    ssb = list(
      status = "approximate",
      definition = "Common-definition SSB from official N-at-age, maturity and observed stock weights.",
      reason = "The SAM fit uses observations copied from catch weights. Its fitted stock-weight surface is unavailable, so the comparison uses the observations directly."
    ),
    recruitment = list(
      status = "approximate",
      definition = "Age-1 recruitment in the same calendar year.",
      reason = "Both use age-1 random-walk recruitment. The integrated boundary states have no initial density in tinyAM."
    )
  )
  list(
    comparison_outputs = comparison_outputs,
    comparison_aggregates = comparison_aggregates,
    comparison_definitions = comparison_definitions
  )
}
