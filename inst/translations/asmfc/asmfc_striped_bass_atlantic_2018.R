translate <- function(source) {
  assessment_id <- source$assessment$assessment_id[[1L]]
  years <- 1982:2017
  ages <- 1:15
  inputs <- source$inputs
  inputs$year <- suppressWarnings(as.numeric(inputs$year))
  inputs$age <- suppressWarnings(as.numeric(inputs$age))
  inputs$value <- suppressWarnings(as.numeric(inputs$value))

  catch_totals <- inputs[inputs$type == "catch" & inputs$measure == "total_numbers", ]
  catch_props <- inputs[inputs$type == "catch" & inputs$measure == "proportion_at_age", ]
  catch_key <- paste(catch_totals$year, catch_totals$fleet)
  catch_props$total <- catch_totals$value[match(paste(catch_props$year, catch_props$fleet), catch_key)]
  if (anyNA(catch_props$total)) cli::cli_abort("Catch proportions do not all have a matching fleet total.")
  catch_props$value <- catch_props$value * catch_props$total
  catch_age <- stats::aggregate(value ~ year + age, catch_props, sum)
  catch_rows <- inputs[rep(1L, nrow(catch_age)), , drop = FALSE]
  catch_rows$type <- "catch"
  catch_rows$measure <- "numbers_at_age"
  catch_rows$basis <- "numbers"
  catch_rows$fleet <- catch_rows$survey <- catch_rows$sex <- catch_rows$region <- catch_rows$season <- ""
  catch_rows$year <- catch_age$year
  catch_rows$year_basis <- "calendar_year"
  catch_rows$age <- catch_age$age
  catch_rows$value <- catch_age$value
  catch_rows$unit <- "fish"
  catch_rows$source_type <- "analysis_derived_input"
  catch_rows$source_reference <- paste(unique(c(catch_totals$source_reference, catch_props$source_reference)), collapse = "; ")
  catch_rows$transformation <- "Multiply each fleet's reported total removals by its reported age proportions, then sum the two fleets by year and age."
  catch_rows$notes <- "Analysis-only pooled catch-at-age. The official model estimates fleet-specific F and selectivity; tinyAM fits one pooled catch series."

  index_totals <- inputs[inputs$type == "index" & inputs$measure == "total_numbers", ]
  index_props <- inputs[inputs$type == "index" & inputs$measure == "proportion_at_age", ]
  index_map <- c(
    "MRIP" = "MRIP CPUE", "CT Trawl" = "CT LISTS", "NYOHS" = "NY OHS",
    "NJ Trawl" = "NJ OT", "DE 30 Trawl" = "DE 30'", "MD SSN" = "MD SSN",
    "DE SSN" = "DE SSN", "ChesMMAP" = "ChesMMAP"
  )
  index_props$source_survey <- index_props$survey
  index_props$survey <- unname(index_map[index_props$source_survey])
  if (anyNA(index_props$survey)) cli::cli_abort("An age-composition index could not be matched to its aggregate survey.")
  index_key <- paste(index_totals$year, index_totals$survey)
  index_props$total <- index_totals$value[match(paste(index_props$year, index_props$survey), index_key)]
  index_props <- index_props[is.finite(index_props$total) & index_props$year %in% years, ]
  index_props$composition_sum <- stats::ave(index_props$value, index_props$year, index_props$survey, FUN = sum)
  index_props <- index_props[is.finite(index_props$composition_sum) & index_props$composition_sum > 0, ]
  index_props$age_index <- index_props$total * index_props$value / index_props$composition_sum
  age_index_rows <- index_props[is.finite(index_props$age_index) & index_props$age_index > 0, ]

  recruitment_index <- index_totals[
    !is.na(index_totals$age) & index_totals$year %in% years &
      index_totals$survey %in% c("NY YOY", "NY Age-1", "NJ YOY", "MD YOY", "MD Age-1", "MDVA YOY"),
  ]
  recruitment_index$age_index <- recruitment_index$value
  index_rows <- rbind(
    age_index_rows[c("year", "age", "survey", "age_index", "sampling_time", "source_reference")],
    recruitment_index[c("year", "age", "survey", "age_index", "sampling_time", "source_reference")]
  )
  index_rows <- index_rows[is.finite(index_rows$age_index) & index_rows$age_index > 0, ]
  index_data <- inputs[rep(1L, nrow(index_rows)), , drop = FALSE]
  index_data$type <- "index"
  index_data$measure <- "numbers_at_age"
  index_data$basis <- "index_scale"
  index_data$year <- index_rows$year
  index_data$year_basis <- "calendar_year"
  index_data$age <- index_rows$age
  index_data$value <- index_rows$age_index
  index_data$fleet <- index_data$sex <- index_data$region <- index_data$season <- ""
  index_data$survey <- index_rows$survey
  index_data$unit <- "source index scale per effort unit"
  index_data$sampling_time <- index_rows$sampling_time
  index_data$source_type <- "analysis_derived_input"
  index_data$source_reference <- index_rows$source_reference
  index_data$transformation <- "Multiply the aggregate relative index by the normalized published age composition; recruitment indices are linked to their Table B10 age."
  index_data$notes <- "Analysis-only age-specific index. Source zero proportions are omitted because tinyAM uses a lognormal likelihood; source composition rows are normalized over available ages."

  maturity <- inputs[inputs$type == "maturity" & inputs$measure == "maturity_at_age", ]
  female <- inputs[inputs$type == "biology" & inputs$measure == "proportion_female_at_age", ]
  maturity$value <- maturity$value * female$value[match(maturity$age, female$age)]
  maturity$source_type <- "analysis_derived_input"
  maturity$source_reference <- paste(unique(c(maturity$source_reference, female$source_reference)), collapse = "; ")
  maturity$transformation <- "Female maturity multiplied by the fixed proportion-female-at-age input."
  maturity$notes <- "Effective mature-female fraction for tinyAM's single maturity surface; original maturity and female proportions remain separate in the canonical database."

  fit_inputs <- inputs[
    !((inputs$type == "catch" & inputs$measure %in% c("total_numbers", "relative_standard_error", "proportion_at_age")) |
      (inputs$type == "index" & inputs$measure %in% c("total_numbers", "abundance_index_cv", "proportion_at_age")) |
      (inputs$type == "maturity" & inputs$measure == "maturity_at_age")),
  ]
  fit_inputs <- rbind(fit_inputs, catch_rows, index_data, maturity)
  surveys <- unique(index_data$survey)
  obs <- .database_to_tam_obs(
    assessment_id, fit_inputs, years = years, ages = ages,
    surveys = surveys, assumptions = source$assumptions
  )
  obs$maturity$spawn_time <- 0
  # SAW-66 Section B4.21.1.2 sets MD SSN selectivity to one above age 3.
  q_age <- ifelse(obs$index$survey == "MD SSN" & obs$index$age > 3, 4L, obs$index$age)
  obs$index$q_key <- interaction(obs$index$survey, factor(q_age, levels = ages),
    drop = TRUE, lex.order = TRUE)
  zero_index_rows <- sum(obs$index$obs <= 0, na.rm = TRUE)
  obs$index <- droplevels(obs$index[is.finite(obs$index$obs) & obs$index$obs > 0, , drop = FALSE])

  list(
    data = obs, years = years, ages = ages,
    N_settings = list(process = "off", init = "free"),
    R_settings = list(process = "iid", mu_form = ~1),
    F_settings = list(process = "cor_rw", mean_ages = 3:8),
    M_settings = list(process = "off", mu_form = NULL, mu_supplied = ~M_assumption),
    catch_settings = list(sd_form = ~1),
    index_settings = list(q_form = ~0 + q_key, sd_form = ~survey)
  )
}

comparison <- function(source, spec) {
  inputs <- source$inputs
  comparison_outputs <- source$outputs
  n_source <- source$outputs[source$outputs$type == "population" & source$outputs$measure == "numbers_at_age", ]
  weight <- inputs[inputs$type == "weight" & inputs$measure == "weight_at_age", ]
  weight_key <- paste(weight$year, weight$age)
  weight_at_age <- weight$value[match(paste(n_source$year, n_source$age), weight_key)]
  if (anyNA(weight_at_age)) cli::cli_abort("A source January-1 weight is missing for a reported abundance age.")
  biomass_age <- source$outputs[rep(1L, nrow(n_source)), , drop = FALSE]
  biomass_age$type <- "biomass"
  biomass_age$measure <- "biomass_at_age"
  biomass_age$year <- n_source$year
  biomass_age$age <- n_source$age
  biomass_age$age_group <- n_source$age_group
  biomass_age$value <- n_source$value * weight_at_age / 1000
  biomass_age$se <- biomass_age$lwr <- biomass_age$upr <- NA_real_
  biomass_age$unit <- "metric tons"
  biomass_age$source_type <- "derived_source_output"
  biomass_age$source_reference <- paste(unique(c(n_source$source_reference, weight$source_reference)), collapse = "; ")
  biomass_age$notes <- "Derived January-1 biomass-at-age: official N-at-age times official January-1 Rivard weight-at-age; uncertainty is unavailable."
  biomass_total <- stats::aggregate(value ~ year, biomass_age, sum)
  biomass_total_rows <- biomass_age[rep(1L, nrow(biomass_total)), , drop = FALSE]
  biomass_total_rows$measure <- "total_biomass"
  biomass_total_rows$year <- biomass_total$year
  biomass_total_rows$age <- biomass_total_rows$age_group <- ""
  biomass_total_rows$value <- biomass_total$value
  biomass_total_rows$notes <- "Derived January-1 total biomass: sum of derived source biomass-at-age; uncertainty is unavailable."
  comparison_outputs <- rbind(comparison_outputs, biomass_age, biomass_total_rows)
  comparison_aggregates <- "biomass"
  comparison_definitions <- list(
    N = list(status = "matched", definition = "Official January-1 abundance-at-age", reason = "The source and tinyAM report abundance at the beginning of the year; the process and likelihood formulations differ."),
    F = list(status = "matched", definition = "Official total instantaneous fishing mortality-at-age", reason = "The translated model pools two fleets and simplifies age selectivity and temporal variation."),
    M = list(status = "matched", definition = "Fixed age-specific source M input", reason = "This is an input consistency check, not an estimated-M comparison."),
    ssb = list(status = "approximate", definition = "Female spawning biomass using the translated effective mature-female fraction", reason = "tinyAM uses January-1 weights and the printed timing convention; the source reports distinct spawning weights and does not provide a complete within-year calculation for direct equivalence."),
    biomass = list(status = "matched", definition = "January-1 biomass calculated from the same source N-at-age and source January-1 weights", reason = "The official age-specific N and weight inputs are used; uncertainty is unavailable."),
    B = list(status = "matched", definition = "January-1 biomass-at-age calculated from the same source N-at-age and weights", reason = "The official age-specific N and weight inputs are used; uncertainty is unavailable."),
    recruitment = list(status = "matched", definition = "Same-calendar-year January-1 abundance at age 1", reason = "The source and tinyAM recruitment definitions align by age and year; the process formulations differ."),
    F_bar = list(status = "approximate", definition = "Population-weighted mean F over ages 3-8", reason = "The source's reported comparison is an unweighted mean over ages 3-8; tinyAM reports an abundance-weighted mean.")
  )
  list(
    comparison_outputs = comparison_outputs,
    comparison_aggregates = comparison_aggregates,
    comparison_definitions = comparison_definitions
  )
}
