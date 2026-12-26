translate <- function(source) {
  years <- 1969:2024
  ages <- 1:26
  inputs <- source$inputs
  stock <- inputs$type == "weight" & inputs$measure == "start_weight_at_age"
  inputs$measure[stock] <- "weight_at_age"
  inputs <- inputs[!(inputs$type == "weight" & inputs$measure == "spawning_weight_at_age"), ]
  catch_weight <- inputs$type == "catch_weight"
  inputs$measure[catch_weight] <- "weight_at_age"
  weights <- .translation_repeat_biology(inputs[catch_weight, ], years, NULL, "Catch weights")
  inputs <- rbind(inputs[!catch_weight, ], weights)

  # Preserve the unknown total-index multiplier by reconstructing native relative indices.
  total <- inputs[inputs$type == "index" & inputs$measure == "total_numbers", ]
  composition <- inputs[inputs$type == "index" & inputs$measure == "proportion_at_age", ]
  key <- function(x) paste(x$survey, x$year)
  if (anyDuplicated(key(total))) cli::cli_abort("Redfish indices need one source total per survey and year.")
  matched <- match(key(composition), key(total))
  if (anyNA(matched)) cli::cli_abort("Redfish survey compositions need matching source totals.")
  index <- composition
  index$value <- composition$value * total$value[matched]
  index$measure <- "numbers_at_age"
  index$unit <- "native survey index"
  index$transformation <- "Original number-index total multiplied by its number proportion at age; no physical multiplier inferred."
  inputs <- rbind(inputs[inputs$type != "index", ], index)
  obs <- .database_to_tam_obs(source$assessment$assessment_id, inputs,
    years = years, ages = ages, assumptions = source$assumptions)
  obs$maturity$spawn_time <- 0.4
  obs$catch$F_age <- tinyAM::cut_ages(obs$catch$age, c(1:9, 26))
  q_age <- ifelse(grepl("fall", obs$index$survey, ignore.case = TRUE),
    pmin(obs$index$age, 4), pmin(obs$index$age, 7))
  obs$index$q_group <- interaction(obs$index$survey, q_age, drop = TRUE)

  N_settings <- list(process = "off", init = "exp")
  R_settings <- list(process = "ar1", mu_form = ~1)
  F_settings <- list(process = "off", mu_form = ~F_age + factor(year))
  M_settings <- list(process = "off", mu_form = NULL, mu_supplied = ~M_assumption)
  catch_settings <- list(sd_form = ~1)
  index_settings <- list(q_form = ~0 + q_group, sd_form = ~0 + survey)

  list(
    data = obs, years = years, ages = ages,
    N_settings = N_settings, R_settings = R_settings,
    F_settings = F_settings, M_settings = M_settings,
    catch_settings = catch_settings, index_settings = index_settings
  )
}

comparison <- function(source, spec) {
  comparison_aggregates <- c("abundance", "ssb")
  comparison_definitions <- list(ssb = list(status = "approximate",
    definition = "Source N and F with shared January stock weights and maturity, surviving to fraction 0.4.",
    reason = "The official spawning-weight schedule differs from January weights; native SSB remains separate."))
  list(
    comparison_aggregates = comparison_aggregates,
    comparison_definitions = comparison_definitions
  )
}
