translate <- function(source) {
  years <- 1961:2025
  ages <- 3:15
  assessment_id <- source$assessment$assessment_id[[1L]]
  surveys <- c("SummerSurvey", "SpringSurvey")

  translation_inputs <- source$inputs
  add_terminal_weight <- function(input_type, measure, output_measure) {
    existing <- translation_inputs[
      translation_inputs$type == input_type &
        translation_inputs$measure == measure &
        translation_inputs$year == "2025",
      , drop = FALSE
    ]
    missing_ages <- setdiff(ages, as.integer(existing$age))
    if (!length(missing_ages)) return(invisible(NULL))
    estimates <- source$outputs[
      source$outputs$type == "biology" &
        source$outputs$measure == output_measure &
        source$outputs$year == 2025 &
        source$outputs$age %in% missing_ages,
      , drop = FALSE
    ]
    if (!setequal(as.integer(estimates$age), missing_ages)) {
      cli::cli_abort("Native SAM terminal weight estimates do not cover the missing ages.")
    }
    added <- translation_inputs[rep(NA_integer_, length(missing_ages)), , drop = FALSE]
    added$assessment_id <- assessment_id
    added$type <- input_type
    added$measure <- measure
    added$basis <- "kg_per_fish"
    added$fleet <- added$survey <- added$sex <- added$region <- added$season <- ""
    added$year <- 2025L
    added$year_basis <- "calendar_year"
    added$age <- as.integer(estimates$age)
    added$value <- as.numeric(estimates$value)
    added$unit <- estimates$unit
    added$sampling_time <- NA_real_
    added$source_type <- "reconstructed_source_input"
    added$source_reference <- estimates$source_reference
    added$transformation <- "Used the official SAM-estimated 2025 surface because the native stock and catch weight input files have no 2025 values."
    added$notes <- "Translation-only value derived from the matching official model output; the canonical input table preserves the missing source input."
    translation_inputs <<- rbind(translation_inputs, added)
    invisible(NULL)
  }
  add_terminal_weight("weight", "weight_at_age", "weight_at_age")
  add_terminal_weight("catch_weight", "weight_at_age", "catch_weight_at_age")

  obs <- .database_to_tam_obs(
    assessment_id,
    translation_inputs,
    years = years,
    ages = ages,
    surveys = surveys,
    assumptions = source$assumptions
  )

  catch_precision <- source$inputs[
    source$inputs$assessment_id == assessment_id &
      source$inputs$type == "catch" &
      source$inputs$measure == "relative_precision_weight",
    , drop = FALSE
  ]
  catch_key <- function(x) paste(x$year, x$age, sep = "\r")
  catch_index <- match(catch_key(obs$catch), catch_key(catch_precision))
  if (anyNA(catch_index)) cli::cli_abort("Catch precision weights do not cover the source catch grid.")
  obs$catch$relative_sd <- 1 / sqrt(as.numeric(catch_precision$value[catch_index]))
  obs$catch$sd_scale <- 1

  obs$index$q_age <- factor(
    ifelse(obs$index$age <= 8, paste0("age", obs$index$age), "ages9_10"),
    levels = c(paste0("age", 3:8), "ages9_10")
  )
  obs$index$q_key <- interaction(
    obs$index$survey, obs$index$q_age,
    drop = TRUE, lex.order = TRUE
  )
  obs$index$sd_age <- factor(obs$index$age, levels = ages)
  obs$index$sd_block <- interaction(
    obs$index$survey, obs$index$sd_age,
    drop = TRUE, lex.order = TRUE
  )

  list(
    data = obs,
    years = years,
    ages = ages,
    N_settings = list(process = "iid", init = "latent", sd_form = ~1),
    R_settings = list(process = "rw", init = "latent"),
    F_settings = list(process = "cor_rw", mu_form = NULL, age_breaks = c(3:11, 16), mean_ages = 4:8),
    M_settings = list(
      process = "off", mu_form = NULL,
      mu_supplied = ~M_assumption
    ),
    catch_settings = list(
      sd_form = ~0 + sd_scale,
      sd_supplied = ~relative_sd
    ),
    index_settings = list(
      q_form = ~0 + q_key,
      sd_form = ~0 + sd_block,
      cor_str = "ar1"
    )
  )
}

comparison <- function(source, spec) {
  comparison_outputs <- source$outputs
  index_predictions <- comparison_outputs$type == "index" &
    comparison_outputs$measure == "predicted_index"
  comparison_outputs$unit[index_predictions] <- "thousand fish per effort-hour"
  q_estimates <- comparison_outputs$type == "catchability" &
    comparison_outputs$measure == "q"
  scaled_columns <- c("value", "se", "lwr", "upr")
  comparison_outputs[index_predictions | q_estimates, scaled_columns] <-
    comparison_outputs[index_predictions | q_estimates, scaled_columns] * 0.001
  comparison_outputs$unit[q_estimates] <- "per effort-hour"
  comparison_outputs$notes[index_predictions | q_estimates] <- paste(
    comparison_outputs$notes[index_predictions | q_estimates],
    "Index and q values scaled by 0.001 for tinyAM's thousand-fish index; the database retains native values."
  )
  comparison_aggregates <- c("abundance", "biomass", "ssb", "recruitment", "F_bar")
  comparison_definitions <- list(
    abundance = list(
      status = "matched",
      definition = "Sum of official N-at-age over ages 3–15+ in the same calendar year.",
      reason = "Age range and units match; the source total is derived from the fitted age-specific population surface and has no separate uncertainty."
    ),
    biomass = list(
      status = "matched",
      definition = "Common-definition total biomass over ages 3–15+ using shared translated stock weights.",
      reason = "Official N and tinyAM N are evaluated with the original annual input weights and SAM-estimated 2025 weights. Native SAM biomass uses fitted weights and is retained separately."
    ),
    ssb = list(
      status = "matched",
      definition = "Common-definition mature biomass over ages 3–15+ using shared translated stock weights and maturity.",
      reason = "Both N surfaces use the same translated biology and zero pre-spawning mortality fractions. Native SAM SSB uses fitted stock weights and is retained separately."
    ),
    recruitment = list(
      status = "matched",
      definition = "Beginning-of-year abundance at age 3 in the same calendar year, in thousand fish.",
      reason = "Recruitment age and units match; the recruitment and initial-state parameterizations differ."
    ),
    F = list(
      status = "approximate",
      definition = "Annual fishing mortality at ages 3–15+.",
      reason = "Both models share one F state across ages 11–15. Source observations and terminal weights are treated as fixed in tinyAM."
    ),
    F_bar = list(
      status = "approximate",
      definition = "Population-weighted F over ages 4–8, recalculated from each model's N and F.",
      reason = "The common-definition comparison uses matching ages and weighting; native SAM arithmetic Fbar is retained separately. The F-state representation remains an approximation."
    ),
    M = list(
      status = "matched",
      definition = "Fixed natural mortality of 0.2 per year over ages 3–15+.",
      reason = "This checks the shared fixed input; neither assessment estimates an M process."
    )
  )
  list(
    comparison_outputs = comparison_outputs,
    comparison_aggregates = comparison_aggregates,
    comparison_definitions = comparison_definitions
  )
}
