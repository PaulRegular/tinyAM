# Aleutian Islands pollock, AFSC 2024, Model 15.1.
translate <- function(source) {
  years <- 1978:2018
  ages <- 1:15
  obs <- .database_to_tam_obs(source$assessment$assessment_id, source$inputs,
    years = years, ages = ages, maturity_multiplier = .5,
    weight_survey = "AI_bottom_trawl", sampling_times = c(AI_bottom_trawl = .5),
    assumptions = source$assumptions)
  obs$maturity$spawn_time <- 2 / 12
  obs$catch$sel_age <- pmin(obs$catch$age, 8)
  obs$pop_covariates$M_prior_group <- 1L

  list(
    data = obs, years = years, ages = ages,
    N_settings = list(process = "off", init = "exp"),
    R_settings = list(process = "iid", mu_form = ~ 1, sd = 0.6),
    F_settings = list(process = "off", mu_form = ~ logistic(sel_age) + ar1(year), age_breaks = c(1:8, 16)),
    M_settings = list(
      process = "off", mu_supplied = ~ I(0.2 / sqrt(1 + 0.2^2)),
      mu_form = ~ 0 + iid(M_prior_group, sd = sqrt(log1p(0.2^2)))
    ),
    catch_settings = list(sd_form = ~ 1),
    index_settings = list(q_form = ~ 0 + I(as.numeric(age == 1)) + I(as.numeric(age == 2)) +
      I(as.numeric(age == 3)) + I(as.numeric(age == 4)), sd_form = ~ 1)
  )
}

comparison <- function(source, spec) {
  comparison_aggregates <- "ssb"
  comparison_definitions <- list(ssb = list(status = "approximate",
    definition = "Native female spawning biomass versus tinyAM female biomass using annual survey weights",
    reason = "The separate official constant population-weight vector is unavailable; source SSB is retained, not reconstructed under invented biology."))

  list(
    comparison_aggregates = comparison_aggregates,
    comparison_definitions = comparison_definitions
  )
}
