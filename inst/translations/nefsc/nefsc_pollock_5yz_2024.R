translate <- function(source) {
  assessment_id <- source$assessment$assessment_id[[1]]
  years <- 1970:2023
  ages <- 1:9
  survey_names <- c(
    "NEFSC Albatross spring trawl survey",
    "NEFSC Bigelow spring trawl survey",
    "NEFSC Albatross fall trawl survey",
    "NEFSC Bigelow fall trawl survey"
  )

  inputs <- source$inputs
  landings <- inputs[inputs$type == "catch" &
    inputs$measure == "landings_numbers_at_age", , drop = FALSE]
  discards <- inputs[inputs$type == "catch" &
    inputs$measure == "discard_numbers_at_age", , drop = FALSE]
  removals <- rbind(landings, discards)
  combined_removals <- stats::aggregate(value ~ year + age, removals, sum)
  catch_rows <- landings[match(
    paste(combined_removals$year, combined_removals$age),
    paste(landings$year, landings$age)
  ), , drop = FALSE]
  catch_rows$value <- combined_removals$value
  catch_rows$measure <- "numbers_at_age"
  catch_rows$basis <- "numbers"
  catch_rows$fleet <- "Combined removals"
  catch_rows$partition <- NA_character_
  catch_rows$sample_size <- NA_real_
  catch_rows$unit <- "thousand fish"
  catch_rows$source_type <- "reconstructed_source_input"
  catch_rows$source_reference <- paste(unique(removals$source_reference), collapse = "; ")
  catch_rows$transformation <- paste(
    "Analysis-only sum of official landings_numbers_at_age and",
    "discard_numbers_at_age by year and age."
  )
  catch_rows$notes <- paste(
    "Combined removals for the tinyAM fit; the original landings and discard",
    "streams remain separate in the canonical database."
  )

  age_index <- inputs[inputs$type == "index" &
    inputs$measure == "biomass_at_age" & inputs$survey %in% survey_names, , drop = FALSE]
  index_compositions <- do.call(rbind, lapply(
    split(age_index, interaction(age_index$survey, age_index$year, drop = TRUE)),
    function(x) {
      x$value <- x$value / sum(x$value)
      x$measure <- "proportion_at_age"
      x$basis <- "proportion_biomass"
      x$unit <- "proportion"
      x$source_type <- "reconstructed_source_input"
      x$transformation <- paste(
        "Analysis-only normalization of native biomass_at_age values within",
        "each survey-year to create the composition input expected by the",
        "shared converter."
      )
      x$notes <- paste(
        "Normalized only for the tinyAM translation; original biomass-scale",
        "age values are retained in the canonical database."
      )
      x
    }
  ))
  index_totals <- inputs[inputs$type == "index" &
    inputs$measure == "relative_biomass_index" & inputs$survey %in% survey_names, , drop = FALSE]
  index_totals$measure <- "total_biomass"
  index_totals$basis <- "biomass"
  index_totals$source_type <- "reconstructed_source_input"
  index_totals$transformation <- paste(
    "Analysis-only relabeling for the shared converter; values and relative",
    "kg-per-tow scale are unchanged."
  )
  index_totals$notes <- paste(
    "Relative survey index, not absolute biomass; retained on the source scale",
    "for reconstructing age-specific abundance indices."
  )

  translation_inputs <- inputs[!(inputs$type == "index" &
    inputs$measure %in% c("biomass_at_age", "relative_biomass_index")), , drop = FALSE]
  translation_inputs <- rbind(translation_inputs, catch_rows,
    index_compositions, index_totals)

  obs <- .database_to_tam_obs(
    assessment_id,
    translation_inputs,
    years = years,
    ages = ages,
    weight_survey = "",
    index_weight_source = "source",
    surveys = survey_names,
    assumptions = source$assumptions
  )

  index_cv <- inputs[inputs$type == "index" &
    inputs$measure == "relative_standard_error" & inputs$survey %in% survey_names, , drop = FALSE]
  index_key <- paste(obs$index$survey, obs$index$year)
  cv_key <- paste(index_cv$survey, index_cv$year)
  cv_index <- match(index_key, cv_key)
  if (anyNA(cv_index)) cli::cli_abort("Every translated survey-age row needs its aggregate source CV.")
  obs$index$relative_sd <- sqrt(log1p(index_cv$value[cv_index]^2))

  list(
    data = obs,
    years = years,
    ages = ages,
    R_settings = list(process = "rw", init = "free"),
    N_settings = list(process = "iid", init = "exp"),
    F_settings = list(process = "cor_ar1", mu_form = ~ factor(age), mean_ages = 5:7),
    M_settings = list(process = "off", mu_form = NULL, mu_supplied = ~M_assumption),
    catch_settings = list(sd_form = ~1),
    index_settings = list(q_form = ~ 0 + q_key, sd_form = ~0,
      sd_supplied = ~relative_sd)
  )
}

comparison <- function(source, spec) {
  comparison_outputs <- source$outputs
  comparison_aggregates <- "abundance"
  comparison_definitions <- list(
    ssb = list(
      status = "matched",
      definition = "Start-of-year spawning-stock biomass using the source maturity and SSB weight-at-age.",
      reason = "The official spawning fraction is zero and the same biological inputs are used in tinyAM."
    ),
    recruitment = list(
      status = "matched",
      definition = "Age-1 abundance in the same calendar year.",
      reason = "The source model represents recruitment at age 1."
    ),
    abundance = list(
      status = "matched",
      definition = "Total abundance over ages 1-9+ at January 1.",
      reason = "Both models report abundance over the same age range and annual timing."
    )
  )
  list(
    comparison_outputs = comparison_outputs,
    comparison_aggregates = comparison_aggregates,
    comparison_definitions = comparison_definitions
  )
}
