# Southern Gulf of St. Lawrence cod, DFO 2019.
translate <- function(source) {
  years <- 1971:2018
  ages <- 3:12 # Published landings at age exclude age 2.
  rv <- "DFO September RV survey"
  mobile <- "Mobile Sentinel August survey"

  rv_weights <- source$inputs[
    source$inputs$type == "weight" &
      source$inputs$measure == "weight_at_age" &
      source$inputs$survey == rv &
      source$inputs$year %in% years &
      source$inputs$age %in% 2:11, ,
    drop = FALSE
  ]
  missing_years <- setdiff(years, unique(rv_weights$year))
  if (!all(missing_years %in% c(1980, 1985))) {
    cli::cli_abort("Only the documented 1980 and 1985 RV weight gaps can be interpolated.")
  }
  interpolated_weights <- do.call(rbind, lapply(missing_years, function(year) {
    rows <- rv_weights[rv_weights$year == year - 1, , drop = FALSE]
    next_year <- rv_weights[rv_weights$year == year + 1, , drop = FALSE]
    if (!setequal(rows$age, 2:11) || !setequal(next_year$age, 2:11)) {
      cli::cli_abort("Adjacent RV weight years must contain ages 2-11 before interpolation.")
    }
    rows <- rows[match(2:11, rows$age), , drop = FALSE]
    next_year <- next_year[match(2:11, next_year$age), , drop = FALSE]
    rows$year <- year
    rows$value <- (rows$value + next_year$value) / 2
    rows$source_type <- "translation_assumption"
    rows$transformation <- "Linear interpolation of RV weights for this fit only."
    rows$notes <- "No official RV weight-at-age was tabulated for this year."
    rows
  }))
  rv_weights <- rbind(rv_weights, interpolated_weights)
  plus_weight <- rv_weights[rv_weights$age == 11, , drop = FALSE]
  plus_weight$age <- 12
  plus_weight$source_type <- "translation_assumption"
  plus_weight$transformation <- "Age-11 RV weight carried forward to the tinyAM 12+ group."
  plus_weight$notes <- "Fit-only proxy; RV weights are not reported for ages 12+."

  landings_at_age <- !is.na(source$inputs$type) &
    source$inputs$type == "catch" &
    !is.na(source$inputs$measure) &
    source$inputs$measure == "landings_numbers_at_age"
  if (!any(landings_at_age)) {
    cli::cli_abort("The source-reported landings-at-age series is missing.")
  }
  catch_proxy <- source$inputs[landings_at_age, , drop = FALSE]
  catch_proxy$measure <- "numbers_at_age"
  catch_proxy$source_type <- "translation_assumption"
  catch_proxy$transformation <- paste(
    "Used source landings-at-age as a fit-only proxy for catch-at-age;",
    "no scaling to total catch was possible because the fitted age",
    "composition was not tabulated."
  )
  catch_proxy$notes <- paste(
    "This is not the official model's catch-at-age input. The source",
    "model fits total catch biomass and age proportions separately."
  )
  inputs <- rbind(
    source$inputs[!landings_at_age, , drop = FALSE], catch_proxy,
    interpolated_weights, plus_weight
  )

  obs <- .database_to_tam_obs(
    source$assessment$assessment_id,
    inputs,
    years = years,
    ages = ages,
    weight_survey = rv,
    sampling_times = c(stats::setNames(0.75, rv), stats::setNames(0.625, mobile)),
    surveys = c(rv, mobile),
    exclude_index_years = stats::setNames(list(c(1980, 1985, 2003)), rv),
    assumptions = source$assumptions
  )
  obs$pop_covariates$M_prior_mean <- ifelse(obs$pop_covariates$age <= 4, 0.65, 0.15)
  obs$catch$age_blocks <- cut_ages(obs$catch$age, c(3, 5, 7, 9, 12))

  list(
    data = obs, years = years, ages = ages,
    R_settings = list(process = "rw", init = "free"),
    N_settings = list(process = "off", init = "exp"),
    F_settings = list(process = "cor_ar1", mu_form = ~ 0 + age_blocks),
    M_settings = list(process = "rw", mu_form = NULL, mu_supplied = ~ M_prior_mean,
      age_breaks = c(3, 5, 9, 12), first_dev_year = 1971L),
    catch_settings = list(sd_form = ~ 1),
    index_settings = list(q_form = ~ 0 + q_key, sd_form = ~ 0 + survey)
  )
}

comparison <- function(source, spec) {
  comparison_outputs <- source$outputs[
    source$outputs$measure %in% c(
      "numbers_at_age", "fishing_mortality_at_age", "SSB", "recruitment"
    ), ,
    drop = FALSE
  ]
  terminal_m <- source$outputs[
    source$outputs$measure == "natural_mortality_at_age", ,
    drop = FALSE
  ]
  if (nrow(terminal_m)) {
    terminal_m <- do.call(rbind, lapply(seq_len(nrow(terminal_m)), function(i) {
      row <- terminal_m[i, , drop = FALSE]
      group_ages <- switch(as.character(row$age_group),
        "5-8" = 5:8,
        "9+" = 9:12,
        integer()
      )
      if (!length(group_ages)) {
        return(NULL)
      }
      row <- row[rep(1L, length(group_ages)), , drop = FALSE]
      row$age <- group_ages
      row$age_group <- NA_character_
      row$notes <- paste(
        row$notes,
        "The reported group value is expanded across its ages for comparison."
      )
      row
    }))
    comparison_outputs <- rbind(comparison_outputs, terminal_m)
  }
  list(comparison_outputs = comparison_outputs)
}

# First fit independent M deviations to initialize the random walks.
warm_start <- function(spec) {
  if (identical(spec$M_settings$process, "rw")) {
    list(M_settings = list(process = "iid"))
  }
}
