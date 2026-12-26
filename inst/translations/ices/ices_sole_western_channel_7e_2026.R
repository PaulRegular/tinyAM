translate <- function(source) {
  years <- 1969:2025
  ages <- 2:12
  assessment_id <- source$assessment$assessment_id[[1L]]
  surveys <- c("UK-CBT-late", "UK-COT", "Q1SWBeam-nonoffset", "FSP-UK")

  index_rows <- source$inputs[
    source$inputs$type == "index" & source$inputs$measure == "numbers_at_age",
    , drop = FALSE
  ]
  index_rows$year <- as.integer(index_rows$year)
  index_rows$age <- as.integer(index_rows$age)
  active <- with(index_rows,
    (survey == "UK-CBT-late" & year %in% 2003:2025 & age %in% 3:11) |
      (survey == "UK-COT" & year %in% 1988:2015 & age %in% 3:11) |
      (survey == "Q1SWBeam-nonoffset" & year %in% 2006:2025 & year != 2022 & age %in% 2:11) |
      (survey == "FSP-UK" & year %in% 2004:2025 & age %in% 2:11)
  )
  index_rows <- index_rows[active & is.finite(index_rows$value) & index_rows$value > 0, , drop = FALSE]
  index_measure <- source$inputs$type == "index" & source$inputs$measure == "numbers_at_age"
  inputs <- rbind(source$inputs[!index_measure, , drop = FALSE], index_rows)

  sampling_times <- c(
    "UK-CBT-late" = 0.5,
    "UK-COT" = 0.5,
    "Q1SWBeam-nonoffset" = 0.175,
    "FSP-UK" = 0.725
  )
  obs <- .database_to_tam_obs(
    assessment_id, inputs, years = years, ages = ages,
    surveys = surveys, sampling_times = sampling_times,
    assumptions = source$assumptions
  )
  obs$index$sd_block <- factor(obs$index$survey, levels = surveys)
  obs$index$q_key <- interaction(
    obs$index$survey, pmin(obs$index$age, 7L), drop = TRUE, sep = "."
  )
  N_settings <- list(process = "off", init = "free")
  R_settings <- list(process = "rw", mu_form = NULL)
  F_settings <- list(process = "cor_ar1", mu_form = ~factor(age), mean_ages = 3:9)
  M_settings <- list(process = "off", mu_form = NULL, mu_supplied = ~M_assumption)
  catch_settings <- list(sd_form = ~1)
  index_settings <- list(q_form = ~0 + q_key, sd_form = ~0 + sd_block)

  list(
    data = obs, years = years, ages = ages,
    N_settings = N_settings, R_settings = R_settings,
    F_settings = F_settings, M_settings = M_settings,
    catch_settings = catch_settings, index_settings = index_settings
  )
}

comparison <- function(source, spec) {
  comparison_aggregates <- c("abundance", "biomass", "ssb", "F_bar")
  comparison_definitions <- list(
    abundance = list(
      status = "matched",
      definition = "Total start-of-year abundance summed over ages 2-12+.",
      reason = "Official N-at-age covers the full fitted age range; total abundance is derived without uncertainty."
    ),
    biomass = list(
      status = "matched",
      definition = "Total biomass over ages 2-12+ using the source stock weights.",
      reason = "The same-age N and stock-weight surfaces reproduce the source total biomass to table rounding."
    ),
    ssb = list(
      status = "matched",
      definition = "SSB from start-of-year N, annual stock weight, and the source age-specific maturity.",
      reason = "The source N, stock-weight, and maturity tables reproduce reported SSB within 0.04%; small differences reflect report rounding."
    ),
    recruitment = list(
      status = "matched",
      definition = "Age-2 abundance in the same calendar year, in thousands of fish.",
      reason = "The recruitment age and units match; population process assumptions differ."
    ),
    F_bar = list(
      status = "matched",
      definition = "Abundance-weighted F over ages 3-9, reconstructed from the source N-at-age and F-at-age.",
      reason = "The database retains native unweighted ICES Fbar separately; the comparison uses a common population-weighted definition."
    ),
    M = list(
      status = "approximate",
      definition = "Natural mortality is compared with the fixed source input of 0.1 per year.",
      reason = "Both sides use the supplied fixed value; equality is an input check, not evidence that M was estimated by either model."
    ),
    M_bar = list(
      status = "approximate",
      definition = "Abundance-weighted Mbar over the model ages, compared with the fixed source input.",
      reason = "Both sides use the supplied fixed value; equality is an input check, not evidence that M was estimated by either model."
    )
  )
  list(
    comparison_aggregates = comparison_aggregates,
    comparison_definitions = comparison_definitions
  )
}
