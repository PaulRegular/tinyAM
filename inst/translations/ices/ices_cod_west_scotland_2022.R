translate <- function(source) {
  years <- 1981:2021
  ages <- 1:7
  assessment_id <- source$assessment$assessment_id[[1L]]
  surveys <- c("WCIBTS.Q1", "IRGFS.Q4", "WCIBTS.Q4", "SCO.Q1", "SCO.Q4")
  obs <- .database_to_tam_obs(
    assessment_id, source$inputs, years = years, ages = ages,
    surveys = surveys, assumptions = source$assumptions
  )
  obs$maturity$spawn_time <- 0

  precision <- source$inputs[source$inputs$measure == "relative_precision_weight", ]
  relative_sd <- function(x, type) {
    weights <- precision[precision$type == type, ]
    key <- function(x) paste(x$year, x$age,
      if (type == "index") x$survey else "", sep = "/")
    at <- match(key(x), key(weights))
    value <- weights$value[at]
    value[is.na(at)] <- 1
    if (any(!is.finite(value) | value <= 0)) cli::cli_abort("Invalid source relative precision.")
    1 / sqrt(value)
  }
  obs$catch$relative_sd <- relative_sd(obs$catch, "catch")
  obs$catch$sd_block <- factor(ifelse(obs$catch$age == 1, "age1",
    ifelse(obs$catch$age == 7, "age7plus", "ages2_6")))
  obs$index$relative_sd <- relative_sd(obs$index, "index")

  # Native age-to-parameter keys: equal keys share q; surveys never share q.
  q_keys <- list(
    WCIBTS.Q1 = 0:5,
    IRGFS.Q4 = c(0, 1, 1),
    WCIBTS.Q4 = c(0, 1, 2, 2),
    SCO.Q1 = c(0:3, 4, 4),
    SCO.Q4 = c(0:3, 4, 4)
  )
  obs$index$q_key <- factor(vapply(seq_len(nrow(obs$index)), function(i) {
    survey <- obs$index$survey[i]
    paste(survey, q_keys[[survey]][obs$index$age[i]], sep = ":")
  }, character(1)))

  list(
    data = obs, years = years, ages = ages,
    N_settings = list(process = "iid", init = "latent", sd_form = ~1),
    R_settings = list(process = "rw", init = "latent"),
    F_settings = list(process = "cor_rw", mu_form = NULL,
      age_breaks = c(1:4, 8), sd_form = ~I(age == 1), mean_ages = 2:5),
    M_settings = list(process = "off", mu_form = NULL, mu_supplied = ~M_assumption),
    catch_settings = list(sd_form = ~0 + sd_block, sd_supplied = ~relative_sd),
    index_settings = list(q_form = ~0 + q_key, sd_form = ~0 + survey,
      sd_supplied = ~relative_sd)
  )
}

comparison <- function(source, spec) {
  comparison_outputs <- source$outputs
  index_predictions <- comparison_outputs$type == "index" &
    comparison_outputs$measure == "predicted_index"
  q_estimates <- comparison_outputs$type == "catchability" & comparison_outputs$measure == "q"
  columns <- c("value", "se", "lwr", "upr")
  comparison_outputs[index_predictions | q_estimates, columns] <-
    comparison_outputs[index_predictions | q_estimates, columns] * 0.001
  irish <- comparison_outputs$survey %in% "IRGFS.Q4"
  comparison_outputs$unit[index_predictions] <- ifelse(irish[index_predictions],
    "thousand fish per minute", "thousand fish per hour")
  comparison_outputs$unit[q_estimates] <- ifelse(irish[q_estimates], "per minute", "per hour")
  comparison_aggregates <- c("abundance", "biomass", "ssb", "recruitment", "F_bar")
  comparison_definitions <- list(
    abundance = list(status = "matched", definition = "Beginning-of-year N summed over ages 1-7+.",
      reason = "Matching calendar years, ages and units; derived official totals have no uncertainty."),
    recruitment = list(status = "matched", definition = "Age-1 recruitment in the same calendar year.",
      reason = "Recruitment age and units match."),
    N = list(status = "matched", definition = "Beginning-of-year N at ages 1-7+.",
      reason = "Matching population ages and timing. Both models integrate over the initial states."),
    F = list(status = "approximate", definition = "Annual F at ages 1-7+.",
      reason = "Both assessments share F across ages 4-7. The translation omits historical catch-scaling parameters."),
    F_bar = list(status = "approximate", definition = "Population-weighted F over ages 2-5 in both models.",
      reason = "Native arithmetic SAM Fbar is retained separately. Both comparison series use abundance weighting."),
    M = list(status = "matched", definition = "Supplied annual Lorenzen M-at-age.",
      reason = "Input-consistency check; M is fixed, not estimated, in both models."),
    M_bar = list(status = "matched", definition = "Population-weighted mean supplied M over matching ages.",
      reason = "Differences reflect population weights, not estimated M."),
    biomass = list(status = "matched", definition = "Biomass at ages 1-7+ under shared source stock weights.",
      reason = "Source weights and beginning-of-year definition match."),
    ssb = list(status = "matched", definition = "Mature biomass at ages 1-7+ with source weights and maturity.",
      reason = "Both models use zero pre-spawning F and M fractions."))
  list(
    comparison_outputs = comparison_outputs,
    comparison_aggregates = comparison_aggregates,
    comparison_definitions = comparison_definitions
  )
}
