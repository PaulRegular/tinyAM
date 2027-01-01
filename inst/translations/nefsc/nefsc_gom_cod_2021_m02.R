translate <- function(source) {
  assessment_id <- source$assessment$assessment_id[[1L]]
  years <- 1982:2019
  ages <- 1:9

  obs <- .database_to_tam_obs(
    assessment_id,
    source$inputs,
    years = years,
    ages = ages,
    sampling_times = c("NEFSC spring" = 0.25, "NEFSC fall" = 0.75),
    assumptions = source$assumptions
  )
  obs$maturity$spawn_time <- 0
  obs$index$q_key <- interaction(obs$index$survey, obs$index$age, drop = TRUE)
  obs$catch$relative_sd <- sqrt(log1p(0.05^2))
  obs$catch$sd_multiplier <- 1
  obs$catch$F_period <- cut(obs$catch$year, c(1981, 1988, 2004, 2019))

  list(
    data = obs, years = years, ages = ages,
    N_settings = list(process = "off", init = "free"),
    R_settings = list(process = "iid", mu_form = ~ 1),
    F_settings = list(
      process = "off", mu_form = ~ rw(year) + logistic(age, by = F_period)
    ),
    M_settings = list(process = "off", mu_form = NULL, mu_supplied = ~ M_assumption),
    catch_settings = list(sd_form = ~ 0 + sd_multiplier, sd_supplied = ~ relative_sd),
    index_settings = list(
      q_form = ~ 0 + survey + logistic(age, by = survey),
      sd_form = ~ 0 + survey
    )
  )
}

comparison <- function(source, spec) {
  comparison_outputs <- source$outputs[
    source$outputs$measure %in% c("SSB", "recruitment", "numbers_at_age",
                                  "total_numbers", "total_biomass"), , drop = FALSE
  ]
  comparison_age_groups <- list(N = list(`4+` = 4:9))
  comparison_aggregates <- c("ssb", "abundance", "biomass")
  comparison_definitions <- list(
    ssb = list(
      status = "approximate",
      definition = "Reported annual SSB using January 1 stock weights and the digitized female maturity curve.",
      reason = "The source does not publish the numeric M02 maturity vector or an explicit spawning-time fraction. tinyAM uses the source January 1 weight convention and sets spawning time to 0; its population estimates also come from a different likelihood and model."
    ),
    recruitment = list(
      status = "matched",
      definition = "Annual age-1 recruitment in thousand fish.",
      reason = "Both assessments report age-1 recruitment in the same calendar year; tinyAM uses a different process likelihood."
    ),
    F_bar = list(
      status = "non_equivalent",
      definition = "The source reports fully selected F, while tinyAM summarizes age-specific F over selected ages.",
      reason = "The source report does not identify the fully selected age range and no numeric official F-at-age surface was recovered."
    ),
    abundance = list(
      status = "matched",
      definition = "Total beginning-of-year numbers across ages 1 to 9+.",
      reason = "Ages 4 to 9+ form one group in the reference. Rounded group totals can differ slightly from the plotted stack height."
    ),
    biomass = list(
      use_reported = TRUE,
      status = "approximate",
      definition = "Total biomass at ages 1 to 9+.",
      reason = "The M02 total biomass plot does not specify within-year timing. The translation uses January weights."
    )
  )
  list(
    comparison_outputs = comparison_outputs,
    comparison_age_groups = comparison_age_groups,
    comparison_aggregates = comparison_aggregates,
    comparison_definitions = comparison_definitions
  )
}
