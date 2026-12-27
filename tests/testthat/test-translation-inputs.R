translation_row <- function(type, measure, basis, survey = NA_character_, fleet = NA_character_,
                year, age, value, unit, sampling_time = NA_real_,
                year_basis = "calendar_year") {
  data.frame(
    assessment_id = "translation_fixture", type, measure, basis, fleet, survey,
    sex = NA_character_, region = NA_character_, season = NA_character_,
    year, year_basis, age, value, unit, sampling_time,
    source_type = "official_table", source_reference = "fixture table",
    transformation = NA_character_, notes = NA_character_,
    stringsAsFactors = FALSE
  )
}

translation_inputs_fixture <- function() {
  do.call(rbind, list(
    translation_row("weight", "weight_at_age", "kg_per_fish",
      survey = "RV",
      year = 2000:2001, age = 1, value = c(1, 1), unit = "kg/fish"
    ),
    translation_row("weight", "weight_at_age", "kg_per_fish",
      survey = "RV",
      year = 2000:2001, age = 2, value = c(2, 2), unit = "kg/fish"
    ),
    translation_row("maturity", "maturity_at_age", "proportion",
      year = 2000:2001,
      age = 1, value = c(0.1, 0.1), unit = "proportion"
    ),
    translation_row("maturity", "maturity_at_age", "proportion",
      year = 2000:2001,
      age = 2, value = c(0.8, 0.8), unit = "proportion"
    ),
    translation_row("catch", "numbers_at_age", "numbers",
      fleet = "fishery",
      year = 2000, age = 1:2, value = c(10, 20), unit = "fish"
    ),
    translation_row("catch", "numbers_at_age", "numbers",
      fleet = "fishery",
      year = 2001, age = 1, value = 30, unit = "fish"
    ),
    translation_row("index", "proportion_at_age", "proportion_numbers",
      survey = "RV",
      year = 2000, age = 1:2, value = c(0.25, 0.75), unit = "proportion",
      sampling_time = 0.75
    ),
    translation_row("index", "total_biomass", "biomass",
      survey = "RV",
      year = 2000, age = NA_real_, value = 1, unit = "t",
      sampling_time = 0.75
    ),
    translation_row("index", "proportion_at_age", "proportion_numbers",
      survey = "Longline",
      year = 2000, age = 1:2, value = c(0.25, 0.75), unit = "proportion"
    ),
    translation_row("index", "total_biomass", "biomass",
      survey = "Longline",
      year = 2000, age = NA_real_, value = 1, unit = "t per tow"
    ),
    translation_row("index", "numbers_at_age", "numbers",
      survey = "RV",
      year = 2001, age = 1:2, value = c(4, 0), unit = "fish",
      sampling_time = 0.75
    ),
    translation_row("index", "numbers_at_age", "numbers",
      survey = "Acoustic",
      year = 2000, age = 1:2, value = c(40, 50), unit = "native survey index",
      sampling_time = 0.25
    ),
    translation_row("index", "numbers_at_age", "numbers",
      survey = "Relative",
      year = 2000, age = 1:2, value = c(2, 3), unit = "survey_index",
      sampling_time = 0.4
    )
  ))
}

test_that("equivalent survey units yield the same age counts and sampling times", {
  inputs <- translation_inputs_fixture()
  sampling_times <- c(Longline = 0.6)
  obs <- .database_to_tam_obs(
    "translation_fixture", inputs,
    years = 2000:2001, ages = 1:2,
    weight_survey = "RV", sampling_times = sampling_times
  )
  expected_age_numbers <- c(0.25, 0.75) / sum(c(0.25, 0.75) * c(1, 2))
  expect_equal(unique(obs$index$unit[obs$index$survey == "RV"]), "thousand fish")
  expect_equal(unique(obs$index$unit[obs$index$survey == "Longline"]), "thousand fish per tow")

  # Equivalent biomass and weight units must give identical numbers of fish.
  for (unit in c("kg", "t", "thousand t", "million t", "million tonnes")) {
    equivalent <- inputs
    total <- equivalent$type == "index" & equivalent$measure == "total_biomass"
    equivalent$unit[total] <- unit
    equivalent$value[total] <- switch(unit,
      kg = 1000,
      t = 1,
      "thousand t" = 1e-3,
      "million t" = 1e-6,
      "million tonnes" = 1e-6
    )
    for (weight_unit in c("kg/fish", "g/fish")) {
      weights <- equivalent$type == "weight"
      equivalent$unit[weights] <- weight_unit
      equivalent$value[weights] <- inputs$value[weights] *
        if (weight_unit == "g/fish") 1000 else 1
      converted <- .database_to_tam_obs(
        "translation_fixture", equivalent,
        years = 2000:2001, ages = 1:2,
        weight_survey = "RV", sampling_times = sampling_times
      )
      expect_equal(converted$index$obs, obs$index$obs)
    }
  }

  expect_equal(
    obs$index$obs[obs$index$year == 2000 & obs$index$survey == "RV"],
    expected_age_numbers
  )
  expect_equal(
    obs$index$obs[obs$index$year == 2000 & obs$index$survey == "Longline"],
    expected_age_numbers
  )
  expect_equal(obs$index$samp_time[obs$index$survey == "RV"], rep(0.75, 4))
  expect_equal(obs$index$samp_time[obs$index$survey == "Longline"], rep(0.6, 2))
  expect_equal(as.character(obs$index$q_block), as.character(obs$index$age))
  expect_equal(length(unique(obs$index$q_key)), 8L)
  expect_equal(obs$index$obs[obs$index$survey == "Acoustic"], c(40, 50))
  expect_equal(obs$index$obs[obs$index$survey == "Relative"], c(2, 3))
  provenance <- attr(obs, "translation")$source_provenance
  expect_equal(setequal(provenance$component, c("catch", "index", "weight", "maturity")), TRUE)
  expect_equal(all(grepl("fixture table", provenance$source_reference)), TRUE)
  expect_equal(grepl(
    "retained on their source scale",
    provenance$method[provenance$component == "index" &
      provenance$survey == "Acoustic"]
  ), TRUE)
  expect_equal(grepl(
    "retained on their source scale",
    provenance$method[provenance$component == "index" &
      provenance$survey == "Relative"]
  ), TRUE)
  expect_equal(obs$catch$obs[obs$catch$year == 2001 & obs$catch$age == 2], NA_real_)
  expect_equal(obs$index$obs[obs$index$year == 2001], c(.004, 0))
})

test_that("weights and maturity retain the specified age and time basis", {
  inputs <- translation_inputs_fixture()
  sampling_times <- c(Longline = 0.6)
  expected_age_numbers <- c(0.25, 0.75) / sum(c(0.25, 0.75) * c(1, 2))
  constant_biology <- .database_to_tam_obs(
    "translation_fixture", inputs,
    years = 2000:2001, ages = 1:2,
    weight_survey = "RV", sampling_times = sampling_times,
    weight_reference_year = 2000, maturity_reference_year = 2000,
    maturity_multiplier = 0.5
  )
  expect_equal(constant_biology$weight$obs[constant_biology$weight$year == 2001], c(1, 2))
  expect_equal(constant_biology$maturity$obs[constant_biology$maturity$year == 2001], c(0.05, 0.4))
  expect_equal(attr(constant_biology, "translation")$maturity_multiplier, 0.5)

  static_inputs <- inputs[!(inputs$type == "weight" |
    inputs$type == "maturity"), , drop = FALSE]
  static_inputs <- rbind(
    static_inputs,
    translation_row("weight", "weight_at_age", "kg_per_fish",
      survey = "RV",
      year = NA_real_, year_basis = NA_character_, age = 1:2,
      value = c(1, 2), unit = "kg/fish"
    ),
    translation_row("maturity", "maturity_at_age", "proportion",
      year = NA_real_, year_basis = NA_character_, age = 1:2,
      value = c(0.1, 0.8), unit = "proportion"
    ),
    translation_row("M", "natural_mortality_at_age", "per_year",
      year = NA_real_, year_basis = NA_character_, age = 1:2,
      value = c(0.2, 0.3), unit = "per year"
    )
  )
  static_obs <- .database_to_tam_obs(
    "translation_fixture", static_inputs,
    years = 2000:2001, ages = 1:2,
    weight_survey = "RV", sampling_times = sampling_times
  )
  expect_equal(static_obs$weight$obs[static_obs$weight$year == 2001], c(1, 2))
  expect_equal(static_obs$maturity$obs[static_obs$maturity$year == 2001], c(0.1, 0.8))
  expect_equal(static_obs$pop_covariates$M_assumption[static_obs$pop_covariates$age == 1], rep(0.2, 2))
  expect_equal(static_obs$pop_covariates$M_assumption[static_obs$pop_covariates$age == 2], rep(0.3, 2))
  expect_equal(grepl(
    "Time-invariant source maturity vector expanded",
    attr(static_obs, "translation")$source_provenance$method[
      attr(static_obs, "translation")$source_provenance$component == "maturity"
    ]
  ), TRUE)

  stock_weight_inputs <- rbind(
    inputs,
    translation_row("weight", "weight_at_age", "kg_per_fish",
      year = 2000:2001,
      age = 1, value = c(10, 10), unit = "kg/fish"
    ),
    translation_row("weight", "weight_at_age", "kg_per_fish",
      year = 2000:2001,
      age = 2, value = c(20, 20), unit = "kg/fish"
    )
  )
  stock_weight_obs <- .database_to_tam_obs(
    "translation_fixture", stock_weight_inputs,
    years = 2000:2001, ages = 1:2,
    sampling_times = sampling_times
  )
  expect_equal(
    stock_weight_obs$weight$obs[stock_weight_obs$weight$year == 2000],
    c(10, 20)
  )
  expect_equal(stock_weight_obs$index$obs[
    stock_weight_obs$index$survey == "RV" & stock_weight_obs$index$year == 2000
  ], expected_age_numbers)
  expected_longline <- c(0.25, 0.75) / sum(c(0.25, 0.75) * c(10, 20))
  expect_equal(stock_weight_obs$index$obs[
    stock_weight_obs$index$survey == "Longline" & stock_weight_obs$index$year == 2000
  ], expected_longline)
  stock_index_weight_obs <- .database_to_tam_obs(
    "translation_fixture", stock_weight_inputs,
    years = 2000:2001, ages = 1:2,
    sampling_times = sampling_times, index_weight_source = "stock"
  )
  expect_equal(stock_index_weight_obs$index$obs[
    stock_index_weight_obs$index$survey == "RV" & stock_index_weight_obs$index$year == 2000
  ], expected_longline)
})

test_that("survey precision rows stay distinct from observation rows", {
  inputs <- translation_inputs_fixture()
  sampling_times <- c(Longline = 0.6)
  obs <- .database_to_tam_obs(
    "translation_fixture", inputs,
    years = 2000:2001, ages = 1:2,
    weight_survey = "RV", sampling_times = sampling_times
  )
  index_sd_inputs <- rbind(
    inputs,
    translation_row("index", "index_sd", "index_scale",
      survey = "RV", year = 2000,
      age = NA_real_, value = 0.1, unit = "t per tow"
    )
  )
  index_sd_obs <- .database_to_tam_obs(
    "translation_fixture", index_sd_inputs,
    years = 2000:2001, ages = 1:2,
    weight_survey = "RV", sampling_times = sampling_times
  )
  expect_equal(index_sd_obs$index$obs, obs$index$obs)

  relative_error_inputs <- rbind(
    inputs,
    translation_row("index", "relative_standard_error", "relative_scale",
      survey = "RV",
      year = 2000, age = 1:2, value = c(0.1, 0.2), unit = "relative standard error"
    )
  )
  relative_error_obs <- .database_to_tam_obs(
    "translation_fixture", relative_error_inputs,
    years = 2000:2001, ages = 1:2,
    weight_survey = "RV", sampling_times = sampling_times
  )
  expect_equal(relative_error_obs$index$obs, obs$index$obs)

  log_index_sd_inputs <- rbind(
    inputs,
    translation_row("index", "log_index_sd", "log_scale",
      survey = "RV", year = 2000,
      age = NA_real_, value = 0.1, unit = "log scale"
    )
  )
  log_index_sd_obs <- .database_to_tam_obs(
    "translation_fixture", log_index_sd_inputs,
    years = 2000:2001, ages = 1:2,
    weight_survey = "RV", sampling_times = sampling_times
  )
  expect_equal(log_index_sd_obs$index$relative_sd[
    log_index_sd_obs$index$survey == "RV" & log_index_sd_obs$index$year == 2000
  ], rep(0.1, 2))
})

test_that("age and year subsetting preserves missing values and plus groups", {
  inputs <- translation_inputs_fixture()
  sampling_times <- c(Longline = 0.6)
  expected_age_numbers <- c(0.25, 0.75) / sum(c(0.25, 0.75) * c(1, 2))
  plus_obs <- .database_to_tam_obs(
    "translation_fixture", inputs,
    years = 2000:2001, ages = 1,
    weight_survey = "RV", sampling_times = sampling_times
  )
  expect_equal(plus_obs$catch$obs[plus_obs$catch$year == 2000], .03)
  expect_equal(
    plus_obs$index$obs[plus_obs$index$year == 2000 &
      plus_obs$index$survey == "RV"],
    sum(expected_age_numbers)
  )
  expect_equal(plus_obs$index$obs[plus_obs$index$survey == "Acoustic"], 90)
  expect_equal(plus_obs$index$obs[plus_obs$index$survey == "Relative"], 5)
  expect_equal(plus_obs$index$obs[plus_obs$index$year == 2001], .004)

  inputs_before <- inputs
  subset_obs <- .database_to_tam_obs(
    "translation_fixture", inputs,
    years = 2001, ages = 2,
    weight_survey = "RV", sampling_times = sampling_times
  )
  expect_equal(inputs, inputs_before)
  for (table in subset_obs) {
    expect_equal(all(table$year == 2001), TRUE)
    expect_equal(all(table$age == 2), TRUE)
  }
  expect_equal(all(is.na(subset_obs$catch$obs)), TRUE)
  expect_equal(subset_obs$index$obs, 0)
  expect_equal(subset_obs$weight$obs, 2)
  expect_equal(subset_obs$maturity$obs, 0.8)
})

test_that("catch compositions require matching totals and fleet catch weights", {
  inputs <- translation_inputs_fixture()
  sampling_times <- c(Longline = 0.6)
  catch_proportion_inputs <- inputs[inputs$type != "catch", , drop = FALSE]
  catch_proportion_inputs <- rbind(
    catch_proportion_inputs,
    translation_row("catch", "proportion_at_age", "proportion_numbers",
      fleet = "fishery",
      year = 2000, age = 1:2, value = c(0.2, 0.7), unit = "proportion"
    ),
    translation_row("catch", "total_numbers", "numbers",
      fleet = "fishery",
      year = 2000, age = NA_real_, value = 400, unit = "thousand fish"
    )
  )
  catch_proportion_obs <- .database_to_tam_obs(
    "translation_fixture", catch_proportion_inputs,
    years = 2000:2001, ages = 1:2,
    weight_survey = "RV", sampling_times = sampling_times
  )
  expect_equal(
    catch_proportion_obs$catch$obs[catch_proportion_obs$catch$year == 2000],
    c(80, 280)
  )
  expect_equal(all(is.na(catch_proportion_obs$catch$obs[
    catch_proportion_obs$catch$year == 2001
  ])), TRUE)
  expect_equal(grepl(
    "without renormalizing",
    attr(catch_proportion_obs, "translation")$catch_method
  ), TRUE)
  missing_catch_total <- catch_proportion_inputs[
    catch_proportion_inputs$measure != "total_numbers", ,
    drop = FALSE
  ]
  catch_error <- tryCatch(.database_to_tam_obs(
    "translation_fixture", missing_catch_total,
    years = 2000:2001, ages = 1:2,
    weight_survey = "RV", sampling_times = sampling_times
  ), error = identity)
  expect_equal(grepl("matching annual total_numbers", conditionMessage(catch_error)), TRUE)

  missing_index_total <- inputs[!(inputs$type == "index" &
    inputs$measure == "total_biomass"), , drop = FALSE]
  index_error <- tryCatch(.database_to_tam_obs(
    "translation_fixture", missing_index_total,
    years = 2000:2001, ages = 1:2,
    weight_survey = "RV", sampling_times = sampling_times
  ), error = identity)
  expect_equal(grepl("no matching total index values", conditionMessage(index_error)), TRUE)

  biomass_catch <- catch_proportion_inputs
  biomass_catch$measure[biomass_catch$measure == "total_numbers"] <- "total_biomass"
  biomass_catch$unit[biomass_catch$measure == "total_biomass"] <- "thousand t"
  biomass_catch$value[biomass_catch$measure == "total_biomass"] <- 0.001
  biomass_catch <- rbind(
    biomass_catch,
    translation_row("catch_weight", "weight_at_age", "kg_per_fish",
      fleet = "fishery",
      year = 2000, age = 1:2, value = c(1000, 2000), unit = "g/fish"
    )
  )
  bc <- .translation_catch_at_age(biomass_catch, 2000:2001, 1:2)$catch
  expect_equal(bc$obs[bc$year == 2000], 1000 * c(0.2, 0.7) / 1.6)
  expect_equal(sum(bc$obs[bc$year == 2000] * c(1, 2)), 1000)
  restricted_bc <- .translation_catch_at_age(biomass_catch, 2000:2001, 2)$catch
  expect_equal(restricted_bc$obs[restricted_bc$year == 2000], 1000 * 0.7 / 1.6)
  biomass_catch$basis[biomass_catch$type == "catch" &
    biomass_catch$measure == "proportion_at_age"] <- "proportion_biomass"
  bc <- .translation_catch_at_age(biomass_catch, 2000:2001, 1:2)$catch
  expect_equal(bc$obs[bc$year == 2000], c(200, 350))
  biomass_catch$measure[biomass_catch$measure == "total_biomass"] <- "total_numbers"
  biomass_catch$unit[biomass_catch$measure == "total_numbers"] <- "fish"
  biomass_catch$value[biomass_catch$measure == "total_numbers"] <- 550
  bc <- .translation_catch_at_age(biomass_catch, 2000:2001, 1:2)$catch
  expect_equal(bc$obs[bc$year == 2000], c(200, 350))
  missing_catch_weights <- biomass_catch[biomass_catch$type != "catch_weight", ]
  weight_error <- tryCatch(.translation_catch_at_age(missing_catch_weights, 2000:2001, 1:2),
    error = identity
  )
  expect_equal(grepl("matching catch weights", conditionMessage(weight_error)), TRUE)
  stock_weights_catch <- biomass_catch
  stock_weights_catch$type[stock_weights_catch$type == "catch_weight"] <- "weight"
  stock_weight_error <- tryCatch(
    .translation_catch_at_age(stock_weights_catch, 2000:2001, 1:2),
    error = identity
  )
  expect_equal(grepl(
    "stock weights are not substituted",
    conditionMessage(stock_weight_error)
  ), TRUE)
})

test_that("joint samples convert to female abundance using sex-specific weights", {
  joint_sample <- transform(
    translation_row("catch", "proportion_at_age", "proportion_numbers",
      fleet = "fishery", year = 2000, age = 1L, value = c(0.25, 0.75), unit = "proportion"
    ),
    sex = c("female", "male"), observation_id = "joint sample"
  )
  joint_weights <- transform(
    translation_row("catch_weight", "weight_at_age", "g_per_fish",
      fleet = "fishery", year = 2000, age = 1L, value = c(1000, 3000), unit = "g/fish"
    ),
    sex = c("female", "male"), observation_id = NA_character_
  )
  joint_total <- transform(
    translation_row("catch", "total_biomass", "biomass",
      fleet = "fishery", year = 2000, age = NA_real_, value = 0.01, unit = "thousand t"
    ),
    observation_id = NA_character_
  )
  female <- .translation_female_biomass_observations(
    rbind(joint_weights, joint_total), joint_sample,
    weight_unit = "g", index_time = 0.5, notes = "Joint-sex fixture."
  )
  expect_equal(female$value, 1000)
  expect_equal(female$sex, "female")
  expect_equal(female$source_reference, "fixture table")
  expect_equal(female$notes, "Joint-sex fixture.")
})

test_that("catch and index multipliers respect reported units", {
  inputs <- translation_inputs_fixture()
  sampling_times <- c(Longline = 0.6)
  thousand_inputs <- inputs
  thousand_inputs$unit[thousand_inputs$type == "catch"] <- "thousand fish"
  thousand_obs <- .database_to_tam_obs(
    "translation_fixture", thousand_inputs,
    years = 2000:2001, ages = 1:2,
    weight_survey = "RV", sampling_times = sampling_times
  )
  expect_equal(
    thousand_obs$catch$obs[thousand_obs$catch$year == 2000],
    c(10, 20)
  )
  expect_equal(
    attr(thousand_obs, "translation")$catch_units$multiplier_to_fish,
    1000
  )
  units <- c("thousands of fish", "millions of fish per tow", "billions of fish",
    "thousand fish (inferred; table unit not stated)", "thousand fish at January 1",
    "10^6 individuals", "1,000,000,000 fish", "mean numbers per tow")
  expect_equal(vapply(units, .translation_number_multiplier, numeric(1), USE.NAMES = FALSE),
    c(1e3, 1e6, 1e9, 1e3, 1e3, 1e6, 1e9, 1))
  expect_error(.translation_number_multiplier("unscaled fish"), "Cannot convert number unit")
  expect_error(.translation_number_multiplier("relative population number"), "Cannot convert number unit")
  expect_equal(.translation_index_multiplier("relative population number"), 1)
  expect_equal(unname(vapply(
    c(
      "native survey index", "survey_index",
      "native survey-index units"
    ),
    .translation_index_multiplier, numeric(1)
  )), c(1, 1, 1))
})

test_that("constant natural mortality expands to each modeled year", {
  inputs <- translation_inputs_fixture()
  sampling_times <- c(Longline = 0.6)
  m_inputs <- inputs[0, ]
  m_inputs <- rbind(
    m_inputs,
    translation_row("M", "natural_mortality_at_age", "per_year",
      year = NA_real_,
      age = 1:2, value = c(0.2, 0.3), unit = "per_year", year_basis = NA_character_
    )
  )
  m <- .database_to_tam_M("translation_fixture", m_inputs, years = 2000:2001, ages = 1:2)
  expect_equal(m$status, "fixed_numerical_input")
  expect_equal(m$surface$M_assumption, c(0.2, 0.2, 0.3, 0.3))
  expect_equal(m$M_settings$process, "off")

  m_slash_year <- m_inputs
  m_slash_year$unit <- "1/year"
  m_slash_year_result <- .database_to_tam_M(
    "translation_fixture", m_slash_year, years = 2000:2001, ages = 1:2
  )
  expect_equal(m_slash_year_result$surface$M_assumption, c(0.2, 0.2, 0.3, 0.3))

  fixed_m_inputs <- rbind(
    inputs,
    translation_row("M", "natural_mortality_at_age", "per_year",
      year = NA_real_,
      age = 1:2, value = c(0.2, 0.3), unit = "per year",
      year_basis = NA_character_
    )
  )
  fixed_m_inputs_before <- fixed_m_inputs
  obs_with_m <- .database_to_tam_obs(
    "translation_fixture", fixed_m_inputs,
    years = 2000:2001, ages = 1:2,
    weight_survey = "RV", sampling_times = sampling_times
  )
  expect_equal(obs_with_m$pop_covariates$M_assumption, c(0.2, 0.2, 0.3, 0.3))
  expect_equal(
    attr(obs_with_m, "translation")$M$status,
    "fixed_numerical_input"
  )
  expect_equal(
    sum(attr(obs_with_m, "translation")$source_provenance$component == "M"),
    1L
  )
  expect_equal(fixed_m_inputs, fixed_m_inputs_before)
})

test_that("starting surfaces use the requested year and age order and require positive values", {
  rows <- data.frame(
    type = "population", measure = "numbers_at_age",
    year = c(2001, 2000, 2001, 2000), age = c(2, 1, 1, 2),
    value = c(4, 1, 3, 2)
  )
  original <- rows
  surface <- .translation_start_surface(
    rows, "population", "numbers_at_age",
    2000:2001, 1:2, 1000
  )
  expect_identical(rows, original)
  expect_identical(dimnames(surface), list(c("2000", "2001"), c("1", "2")))
  expect_identical(unname(surface), matrix(c(1000, 3000, 2000, 4000), 2))
  fails <- function(x) {
    inherits(try(.translation_start_surface(
      x, "population",
      "numbers_at_age", 2000:2001, 1:2
    ), silent = TRUE), "try-error")
  }
  expect_true(fails(rows[-1, ]))
  expect_true(fails(rbind(rows, rows[1, ])))
  rows$value[1] <- 0
  expect_true(fails(rows))
  rows$value[1] <- Inf
  expect_true(fails(rows))
})

test_that("common biomass unit names are recognised", {
  expect_true(.translation_biomass_to_kg(12, "metric tons") == 12000)
  expect_true(.translation_biomass_to_kg(12, "metric tonnes") == 12000)
  expect_true(.translation_biomass_to_kg(12, "million metric tons") == 12e9)
})

test_that("southern Argentine hake uses July weights and the source M vector", {
  # This preliminary stock is absent from the SAIO release. Synthetic values
  # on its documented age and year grids exercise the recipe independently.
  assessment_id <- "argentina_merluccius_hubbsi_south_41s_2025"
  age_grid <- expand.grid(year = 1986:2024, age = 1:7)
  survey_grid <- expand.grid(year = 2011:2024, age = 1:7)
  age_vector <- data.frame(year = NA_integer_, age = 1:7)
  fixture_rows <- function(type, measure, basis, grid, value, unit,
                           survey = NA_character_, season = NA_character_) {
    data.frame(
      assessment_id, type, measure, basis, survey,
      fleet = NA_character_, sex = NA_character_, region = NA_character_, season,
      year = grid$year, year_basis = ifelse(is.na(grid$year), NA_character_, "calendar_year"),
      age = grid$age, value, unit, sampling_time = NA_real_,
      source_type = "synthetic", source_reference = "test fixture",
      transformation = NA_character_, notes = NA_character_
    )
  }
  record <- list(
    assessments = data.frame(assessment_id, terminal_year = 2024L),
    inputs = rbind(
      fixture_rows("catch", "numbers_at_age", "numbers", age_grid, 100, "fish"),
      fixture_rows("index", "numbers_at_age", "numbers", survey_grid, 200, "fish",
        survey = "INIDEP global winter survey"),
      fixture_rows("weight", "weight_at_age", "kg_per_fish", age_vector, 1, "kg/fish",
        season = "1 January"),
      fixture_rows("weight", "weight_at_age", "kg_per_fish", age_vector, 2, "kg/fish",
        season = "1 July"),
      fixture_rows("maturity", "maturity_at_age", "proportion", age_vector, 0.5, "proportion"),
      fixture_rows("M", "natural_mortality_at_age", "rate", age_vector, 0.3, "per year")
    ),
    assumptions = data.frame(assessment_id = character()),
    outputs = data.frame(assessment_id, type = "biomass", measure = "spawning_biomass",
      year = 2024L, value = 321, unit = "tonnes", age = NA_integer_, age_group = "",
      se = NA_real_, lwr = NA_real_, upr = NA_real_)
  )
  original <- record
  local_mocked_bindings(fit_tam = function(...) stop("Unexpected fit"))
  stock <- translate_assessment(assessment_id, database = record, tier = "preliminary")
  official <- make_tam_ref(assessment_id, database = record, tier = "preliminary")

  expect_identical(record, original)
  expect_identical(attr(stock, "assessment_provenance")$translation_tier, "preliminary")
  expect_identical(stock$years, 1986:2024)
  expect_identical(stock$ages, 1:7)
  expect_true(check_tam_data(stock$data, quiet = TRUE))
  expect_true(nrow(stock$data$catch) == 273L)
  expect_true(nrow(stock$data$index) == 98L)
  expect_identical(unique(stock$data$index$survey), "INIDEP global winter survey")
  expect_true(all(stock$data$index$samp_time == 0.5))
  expect_true(all(stock$data$weight$obs == 2))
  expect_true(all(stock$data$pop_covariates$M_assumption == 0.3))
  expect_identical(official$pop$ssb$est[official$pop$ssb$year == 2024], 321)
  expect_identical(stock$N_settings$init, "exp")
  expect_identical(stock$R_settings$process, "iid")
  expect_identical(stock$F_settings$process, "rw")
  expect_identical(stock$M_settings$process, "off")
  expect_identical(deparse(stock$M_settings$mu_supplied), "~M_assumption")
  expect_identical(deparse(stock$index_settings$q_form), "~1")
  expect_identical(deparse(stock$index_settings$sd_form), "~1")
})
