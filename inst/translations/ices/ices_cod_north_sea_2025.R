# Northern Shelf cod, ICES 2025. Combine the three substocks into one population.
translate <- function(source) {
  ## Observations ----
  years <- 1983:2022
  ages <- 1:7
  inputs <- source$inputs

  # The source supplies separate weights and maturity for each substock.
  collapse_biology <- function(inputs, type, measure) {
    rows <- inputs[inputs$type == type & inputs$measure == measure &
      !is.na(inputs$region), , drop = FALSE]
    rows$value <- as.numeric(rows$value)
    collapsed <- stats::aggregate(
      value ~ year + age, rows,
      function(x) mean(x[is.finite(x)])
    )
    rows <- rows[match(
      paste(collapsed$year, collapsed$age),
      paste(rows$year, rows$age)
    ), , drop = FALSE]
    rows$value <- collapsed$value
    rows$region <- NA_character_
    rows$notes <- paste(
      rows$notes,
      "Arithmetic mean of available Northwestern, Southern and Viking input values for a single-stock approximation."
    )
    rbind(inputs[!(inputs$type == type & inputs$measure == measure), ], rows)
  }

  inputs <- collapse_biology(inputs, "weight", "weight_at_age")
  inputs <- collapse_biology(inputs, "maturity", "maturity_at_age")

  obs <- .database_to_tam_obs(
    source$assessment$assessment_id,
    inputs,
    years = years,
    ages = ages,
    surveys = "Survey_Q34",
    assumptions = source$assumptions
  )

  ## Arguments for fit_tam() ----
  list(
    data = obs, years = years, ages = ages,
    N_settings = list(process = "iid", init = "free"),
    R_settings = list(process = "rw", init = "free"),
    F_settings = list(process = "cor_rw", mu_form = NULL),
    M_settings = list(process = "off", mu_form = NULL, mu_supplied = ~ M_assumption),
    catch_settings = list(sd_form = ~ 1),
    index_settings = list(q_form = ~ mono(q_key), sd_form = ~ 1, sd_supplied = ~ relative_sd)
  )
}

# Sum official substock totals and weight mortality rates by abundance.
comparison <- function(source, spec) {
  aggregate_rows <- function(rows, group_columns, weights = NULL) {
    groups <- split(seq_len(nrow(rows)), .translation_key(rows, group_columns))
    do.call(rbind, lapply(groups, function(index) {
      group <- rows[index, , drop = FALSE]
      result <- group[1, , drop = FALSE]
      values <- as.numeric(group$value)
      if (is.null(weights)) {
        result$value <- sum(values, na.rm = TRUE)
      } else {
        result$value <- stats::weighted.mean(values, weights[index], na.rm = TRUE)
      }
      result$region <- NA_character_
      for (name in intersect(c("se", "lwr", "upr"), names(result))) {
        result[[name]] <- NA_real_
      }
      result$notes <- paste(
        result$notes[1],
        "Substock estimates combined for comparison; uncertainty is not combined."
      )
      result
    }))
  }

  outputs <- source$outputs
  population <- .translation_measure(outputs, "population", "numbers_at_age")
  population_age <- suppressWarnings(as.integer(as.character(population$age)))
  comparison_outputs <- list(aggregate_rows(population, c("year", "age")))
  for (measure in c("SSB", "recruitment", "total_biomass", "predicted_catch")) {
    comparison_outputs[[length(comparison_outputs) + 1L]] <- aggregate_rows(
      outputs[outputs$measure == measure, , drop = FALSE], "year"
    )
  }

  for (measure in c("fishing_mortality_at_age", "natural_mortality_at_age")) {
    rows <- outputs[outputs$measure == measure, , drop = FALSE]
    n_rows <- population[match(
      paste(rows$year, rows$age, rows$region),
      paste(population$year, population$age, population$region)
    ), , drop = FALSE]
    comparison_outputs[[length(comparison_outputs) + 1L]] <- aggregate_rows(
      rows, c("year", "age"), as.numeric(n_rows$value)
    )
  }

  # Use substock abundance at ages 2-4 to weight the official mean F.
  fbar <- outputs[outputs$measure == "Fbar", , drop = FALSE]
  fbar_weights <- stats::aggregate(
    value ~ year + region,
    population[population_age %in% 2:4, , drop = FALSE], sum
  )
  fbar_weight <- fbar_weights$value[match(
    paste(fbar$year, fbar$region),
    paste(fbar_weights$year, fbar_weights$region)
  )]
  comparison_outputs[[length(comparison_outputs) + 1L]] <- aggregate_rows(
    fbar, "year", fbar_weight
  )
  list(comparison_outputs = do.call(rbind, comparison_outputs))
}
