translate <- function(source) {
  years <- 1978:2023
  ages <- 2:11
  inputs <- source$inputs

  catch_input <- inputs[
    inputs$type == "catch" & inputs$measure == "numbers_at_age" &
      inputs$season == "fall" & inputs$fleet == "Fixed gear", ,
    drop = FALSE
  ]
  catch_values <- stats::aggregate(value ~ year + age, catch_input, sum)
  catch_input <- inputs[rep(NA_integer_, nrow(catch_values)), , drop = FALSE]
  catch_input$assessment_id <- source$assessment$assessment_id
  catch_input$type <- "catch"
  catch_input$measure <- "numbers_at_age"
  catch_input$basis <- "numbers"
  catch_input$fleet <- "Fixed gear, regions summed"
  catch_input$survey <- catch_input$sex <- catch_input$region <- ""
  catch_input$season <- "fall"
  catch_input$year <- catch_values$year
  catch_input$year_basis <- "calendar_year"
  catch_input$age <- catch_values$age
  catch_input$value <- catch_values$value
  catch_input$unit <- "thousand fish"
  catch_input$source_type <- "translation_assumption"
  catch_input$source_reference <- "DFO Research Document 2024/058, Table 6"
  catch_input$transformation <- "Summed fixed-gear catch-at-age across North, Middle, and South regions."
  catch_input$notes <- paste(
    "The source has three regional populations. The 2024 mobile catch table",
    "is excluded because it repeats fixed-gear values."
  )

  index_input <- inputs[inputs$type == "index" & inputs$measure == "numbers_at_age", ,
    drop = FALSE
  ]
  cpue <- index_input$survey == "Fall fixed-gear CPUE"
  index_input$survey[cpue] <- paste(
    index_input$survey[cpue], index_input$region[cpue], sep = " - "
  )

  weight_input <- inputs[
    inputs$type == "catch_weight" & inputs$measure == "weight_at_age" &
      inputs$season == "fall" & is.finite(inputs$value) & inputs$value > 0, ,
    drop = FALSE
  ]
  pooled_weight <- stats::aggregate(value ~ year + age, weight_input, mean)
  weight_matrix <- matrix(
    NA_real_, length(years), length(ages),
    dimnames = list(year = years, age = ages)
  )
  weight_matrix[cbind(
    match(pooled_weight$year, years), match(pooled_weight$age, ages)
  )] <- pooled_weight$value

  for (j in seq_along(ages)) {
    observed <- is.finite(weight_matrix[, j])
    weight_matrix[, j] <- stats::approx(
      years[observed], weight_matrix[observed, j], xout = years, rule = 2
    )$y
  }

  stock_weight <- weight_matrix
  stock_weight[-1, -1] <- sqrt(
    weight_matrix[-length(years), -length(ages)] * weight_matrix[-1, -1]
  )

  weight_grid <- expand.grid(year = years, age = ages)
  weight_rows <- inputs[rep(NA_integer_, nrow(weight_grid)), , drop = FALSE]
  weight_rows$assessment_id <- source$assessment$assessment_id
  weight_rows$type <- "weight"
  weight_rows$measure <- "weight_at_age"
  weight_rows$basis <- "kg_per_fish"
  weight_rows$fleet <- weight_rows$survey <- weight_rows$sex <- weight_rows$region <- ""
  weight_rows$season <- "fall"
  weight_rows$year <- weight_grid$year
  weight_rows$year_basis <- "calendar_year"
  weight_rows$age <- weight_grid$age
  weight_rows$value <- as.vector(stock_weight)
  weight_rows$unit <- "kg per fish"
  weight_rows$source_type <- "translation_assumption"
  weight_rows$source_reference <- paste(
    "DFO Research Document 2024/058, Tables 7 and 11;",
    "DFO Research Document 2022/068, p. 6"
  )
  weight_rows$transformation <- paste(
    "Arithmetic mean of available fixed/mobile and regional source weights",
    "for each year-age; gaps interpolated by age. For ages above 2 and years",
    "after 1978, beginning-year weight is the geometric mean of age a-1 in",
    "year t-1 and age a in year t. Edge cells retain same-year source weight."
  )
  weight_rows$notes <- paste(
    "Fit-only pooled stock weights; the source model fits three regions and",
    "the aggregation of regional/gear weights is not fully specified."
  )

  maturity_grid <- expand.grid(year = years, age = ages)
  maturity_rows <- inputs[rep(NA_integer_, nrow(maturity_grid)), , drop = FALSE]
  maturity_rows$assessment_id <- source$assessment$assessment_id
  maturity_rows$type <- "maturity"
  maturity_rows$measure <- "maturity_at_age"
  maturity_rows$basis <- "proportion"
  maturity_rows$fleet <- maturity_rows$survey <- maturity_rows$sex <- maturity_rows$region <- ""
  maturity_rows$season <- "fall"
  maturity_rows$year <- maturity_grid$year
  maturity_rows$year_basis <- "calendar_year"
  maturity_rows$age <- maturity_grid$age
  maturity_rows$value <- as.numeric(maturity_grid$age >= 4)
  maturity_rows$unit <- "proportion"
  maturity_rows$source_type <- "translation_assumption"
  maturity_rows$source_reference <- "DFO Research Document 2022/068, p. 10"
  maturity_rows$transformation <- "Knife-edge maturity: ages 2-3 immature; ages 4-11+ mature."
  maturity_rows$notes <- ""

  fit_inputs <- rbind(catch_input, index_input, weight_rows, maturity_rows)
  obs <- .database_to_tam_obs(
    source$assessment$assessment_id,
    fit_inputs,
    years = years,
    ages = ages,
    sampling_times = c(
      "Fall fixed-gear CPUE - North" = 0.8,
      "Fall fixed-gear CPUE - Middle" = 0.8,
      "Fall fixed-gear CPUE - South" = 0.8,
      "4Tmno acoustic survey" = 0.8,
      "DFO multispecies RV survey" = 0.75
    ),
    surveys = c(
      "Fall fixed-gear CPUE - North",
      "Fall fixed-gear CPUE - Middle",
      "Fall fixed-gear CPUE - South",
      "4Tmno acoustic survey",
      "DFO multispecies RV survey"
    ),
    assumptions = source$assumptions
  )

  obs$maturity$spawn_time <- 212 / 365
  obs$pop_covariates$M_process_center <- 0.2
  obs$pop_covariates$age_blocks <- cut_ages(
    obs$pop_covariates$age, c(2, 7, 11)
  )

  is_cpue <- grepl("Fall fixed-gear CPUE", obs$index$survey, fixed = TRUE)
  first_cpue_year <- min(obs$index$year[is_cpue])
  obs$index$cpue_year <- ifelse(is_cpue, obs$index$year, first_cpue_year)
  obs$index$cpue_active <- as.numeric(is_cpue)

  list(
    data = obs,
    years = years,
    ages = ages,
    N_settings = list(process = "iid", init = "exp"),
    R_settings = list(process = "rw"),
    F_settings = list(process = "cor_rw", mean_ages = 5:10),
    M_settings = list(
      process = "cor_ar1", mu_form = NULL,
      mu_supplied = ~M_process_center,
      age_breaks = c(2, 7, 11)
    ),
    catch_settings = list(sd_form = ~1),
    index_settings = list(
      q_form = ~0 + survey + mono(age, by = survey) +
        rw(cpue_year, by = cpue_active),
      q_link = "log",
      sd_form = ~0 + survey
    )
  )
}

comparison <- function(source, spec) {
  comparison_outputs <- source$outputs[
    source$outputs$measure %in% c(
      "numbers_at_age", "fishing_mortality_at_age", "biomass_at_age",
      "mature_biomass_at_age", "recruitment", "Fbar", "total_numbers",
      "total_biomass", "SSB"
    ) &
      (is.na(source$outputs$region) | !nzchar(source$outputs$region)) &
      !(source$outputs$measure %in% c("total_numbers", "total_biomass") &
          !is.na(source$outputs$age_group)), ,
    drop = FALSE
  ]
  comparison_outputs$age[comparison_outputs$measure == "SSB"] <- NA_integer_
  comparison_outputs$age_group[comparison_outputs$measure == "SSB"] <- NA_character_
  comparison_aggregates <- "ssb"

  comparison_definitions <- list(
    B = list(
      status = "approximate",
      definition = "Official August 1 biomass at age compared with tinyAM annual biomass at age",
      reason = "The official output is August 1 biomass; tinyAM biomass-at-age is a start-of-year quantity."
    ),
    biomass = list(
      status = "approximate",
      definition = "Official August 1 total biomass compared with tinyAM annual biomass",
      reason = "The official output is August 1 biomass; tinyAM annual biomass uses its model reporting convention."
    ),
    ssb = list(
      status = "matched",
      definition = "August 1 mature biomass at ages 4-11+",
      reason = "Both use the ages 4+ maturity convention and August 1 timing; tinyAM pools three regional populations and uses approximate pooled weights."
    ),
    F_bar = list(
      status = "matched",
      definition = "January 1 abundance-weighted F at ages 5-10",
      reason = "The source and tinyAM calculations use ages 5-10; tinyAM represents the three source regions as one population."
    )
  )
  list(
    comparison_outputs = comparison_outputs,
    comparison_aggregates = comparison_aggregates,
    comparison_definitions = comparison_definitions
  )
}
