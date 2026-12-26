# Eastern Bering Sea northern rock sole, AFSC 2024, Model 24.2.
translate <- function(source) {
  years <- 1982:2023
  ages <- 5:20
  inputs <- source$inputs

  compositions <- inputs[inputs$measure == "proportion_at_age" & inputs$year %in% years, ]
  observations <- .translation_female_biomass_observations(
    inputs, compositions,
    weight_unit = "kg",
    index_time = 0.5,
    notes = "Translation only: female numbers from total biomass and joint-sex compositions with original sex-specific kg weights; both sexes enter the denominator before retaining females."
  )
  biology <- inputs[inputs$sex == "female" & inputs$type %in% c("weight", "maturity"), ]

  obs <- .database_to_tam_obs(
    source$assessment$assessment_id,
    rbind(observations, biology),
    years = years,
    ages = ages,
    assumptions = source$assumptions
  )
  obs$maturity$spawn_time <- 1 / 12
  obs$index$log_sd <- .afsc_survey_log_sd(inputs, obs$index$year)
  obs$pop_covariates$M_prior_group <- factor("female_stock")
  obs$index$sd_multiplier <- 1
  obs$catch$sel_age <- pmin(obs$catch$age, 17)

  list(
    data = obs, years = years, ages = ages,
    N_settings = list(process = "off", init = "free"),
    R_settings = list(process = "iid", mu_form = ~ 1, sd = 0.6),
    F_settings = list(
      process = "off", mu_form = ~ logistic(sel_age) + ar1(year),
      age_breaks = c(5:17, 21)
    ),
    M_settings = list(
      process = "off", mu_form = ~ 0 + iid(M_prior_group, sd = 0.2),
      mu_supplied = ~ I(0.15)
    ),
    catch_settings = list(sd_form = ~ 1),
    index_settings = list(q_form = ~ logistic(age), sd_form = ~ 0 + sd_multiplier, sd_supplied = ~ log_sd)
  )
}

comparison <- function(source, spec) {
  comparison_outputs <- source$outputs[source$outputs$sex == "female", ]
  ssb_age <- comparison_outputs[comparison_outputs$measure == "numbers_at_age", ]
  biology <- .afsc_sole_biology(source$inputs, comparison_outputs, ssb_age)
  ssb_age$value <- ssb_age$value * 1000 * biology$weight *
    biology$maturity * exp(-(.192 + biology$F) / 12)
  ssb_age <- .afsc_mature_biomass(ssb_age,
    "Female February 1 mature biomass from rounded official N, derived F, rounded estimated female M and original biology; million fish times kg times 1000 gives tonnes. No uncertainty reconstructed.")
  ssb_age$se <- ssb_age$lwr <- ssb_age$upr <- NA_real_
  comparison_outputs <- rbind(comparison_outputs, ssb_age)
  comparison_definitions <- list(
    N = list(status = "matched", definition = "Female begin-year abundance at age", reason = "Male states remain canonical, outside this translation."),
    F = list(status = "approximate", definition = "Female F at age from reported curve parameters", reason = "Source F reconstructed from rounded parameters and deviations, with no joint covariance."),
    F_bar = list(status = "approximate", definition = "N-weighted mean of reconstructed female F", reason = "Source F comes from rounded curve parameters and deviations, not an exact native F surface."),
    abundance = list(status = "matched", definition = "Total female abundance at modeled ages", reason = "Not combined-sex stock abundance."),
    recruitment = list(status = "matched", definition = "Female age-5 entry in the same calendar year", reason = "Comparison uses official female N at age 5, not combined-sex age-1 recruitment."),
    ssb = list(status = "approximate", definition = "Female February 1 SSB at modeled ages", reason = "Calculated from rounded official states and parameters without covariance."))

  list(
    comparison_outputs = comparison_outputs,
    comparison_definitions = comparison_definitions
  )
}
