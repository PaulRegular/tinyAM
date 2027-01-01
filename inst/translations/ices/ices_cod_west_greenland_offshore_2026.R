translate <- function(source) {
  years <- 2000:2025
  ages <- 2:10

  # SAM estimates a complete stock-weight surface from sparse measurements.
  inputs <- source$inputs
  sw <- subset(source$outputs, measure == "weight_at_age")
  weight <- inputs[rep(which(inputs$type == "weight")[1], nrow(sw)), ]
  fields <- c("year", "age", "value", "unit", "source_type", "source_reference", "notes")
  weight[fields] <- sw[fields]
  weight$transformation <- "Hold the fitted SAM stock weights fixed for the biomass calculation."
  inputs <- rbind(subset(inputs, type != "weight"), weight)

  obs <- .database_to_tam_obs(
    source$assessment$assessment_id,
    inputs,
    years = years,
    ages = ages,
    assumptions = source$assumptions
  )
  obs$maturity$spawn_time <- 0
  obs$catch$sd_key <- factor(pmin(obs$catch$age, 4))
  obs$index$q_key <- with(obs$index, interaction(survey,
    ifelse(survey == "GillnetSurveyIndex", pmax(3, pmin(age, 5)), age), drop = TRUE))
  obs$index$sd_key <- with(obs$index, interaction(survey,
    ifelse(survey == "GillnetSurveyIndex", pmin(age, 4), ifelse(age == 5, 4, age)),
    drop = TRUE))

  list(
    data = obs,
    years = years,
    ages = ages,
    N_settings = list(process = "off", init = "exp"),
    R_settings = list(process = "rw", mu_form = NULL),
    F_settings = list(
      process = "rw", mu_form = NULL,
      age_breaks = c(2:9, 11), mean_ages = 5:8
    ),
    M_settings = list(process = "off", mu_form = NULL, mu_supplied = ~M_assumption),
    catch_settings = list(sd_form = ~0 + sd_key),
    index_settings = list(cor_str = "ar1", q_form = ~0 + q_key, sd_form = ~0 + sd_key)
  )
}

comparison <- function(source, spec) {
  comparison_age_groups <- list(F = list(`9-10+` = 9:10))
  comparison_aggregates <- c("abundance", "biomass", "ssb", "F_bar", "M_bar")
  list(
    comparison_age_groups = comparison_age_groups,
    comparison_aggregates = comparison_aggregates
  )
}
