# Exercise both survey conversions without distributing a SAIO release.
cod_translation_data <- function() {
  id <- "dfo_cod_2j3kl_2025"
  grid <- expand.grid(year = 1968:2024, age = 2:14)
  rows <- function(x, type, measure, unit, value, survey = NA_character_, time = NA_real_) {
    data.frame(assessment_id = id, type, measure, unit, value, survey,
      sampling_time = time, year = x$year, age = x$age, year_basis = "calendar_year",
      basis = "numbers", fleet = NA_character_, sex = NA_character_,
      region = NA_character_, season = NA_character_, source_type = "fixture",
      source_reference = "synthetic", transformation = "", notes = "")
  }
  smith <- "Smith Sound acoustic survey"
  inputs <- rbind(
    rows(grid, "catch", "numbers_at_age", "thousand fish", 20),
    rows(grid, "weight", "weight_at_age", "kg/fish", 2),
    rows(grid, "maturity", "maturity_at_age", "proportion", 0.5),
    rows(subset(grid, year %in% 1995:2008), "index", "numbers_at_age",
      "mean numbers per tow", 3, "DFO fall RV survey", 0.75),
    rows(data.frame(year = 1998, age = NA), "index", "total_biomass", "t", 100, smith, 0.25),
    rows(data.frame(year = 1998, age = c(2, 3, 14)), "index", "numbers_at_age",
      "fish_sampled", c(1, 3, 0), smith, 0.25)
  )
  list(assessments = data.frame(assessment_id = id), inputs = inputs,
    assumptions = data.frame(assessment_id = id, component = "M", setting = "estimated", value = ""),
    outputs = data.frame(assessment_id = c(id, id, "unrelated"), measure = "Mbar",
      value = c(0.2, 0.4, 1.2)), database_release = "fixture")
}

test_that("the registered recipe translates only the selected assessment", {
  db <- cod_translation_data()
  id <- db$assessments$assessment_id
  registry <- list_translations()
  expect_false(anyDuplicated(registry$assessment_id) > 0)
  expect_true(id %in% list_translations("curated")$assessment_id)
  for (i in seq_len(nrow(registry))) {
    expect_true(is.function(tinyAM:::.load_translation(registry[i, ])))
    note <- system.file("translations", registry$authority[i],
      paste0(registry$assessment_id[i], ".md"), package = "tinyAM", mustWork = TRUE)
    expect_true(startsWith(readLines(note, n = 1L, encoding = "UTF-8"), "### "))
  }
  cod <- translate_assessment(id, database = db)
  expect_s3_class(cod, "tam_translation")
  expect_s3_class(cod$data, "tam_data")
  expect_true(check_tam_data(cod$data, quiet = TRUE))
  expect_identical(cod$years, 1968:2024)
  expect_identical(cod$ages, 2:14)
  expect_equal(nrow(cod$data$catch), 57 * 13)
  expect_equal(unique(cod$data$pop_covariates$M_assumption), 0.3)
  index <- cod$data$index
  expect_equal(index$obs[index$survey == "Smith Sound acoustic survey"], c(12.5, 37.5))
  expect_equal(nlevels(index$q_key), 7)
  expect_output(print(cod), "Northern cod")
  expect_output(print(cod), "fixture")
  expect_true(all(names(cod) %in% names(formals(fit_tam))))
})

test_that("recipe options select surveys before the model is prepared", {
  db <- cod_translation_data()
  db$database_key <- "example-release"
  id <- db$assessments$assessment_id
  rv <- translate_assessment(id, database = db, smith_sound = FALSE)
  expect_identical(unique(rv$data$index$survey), "DFO fall RV survey")
  expect_equal(rv$index_settings$sd_form, ~ 1, ignore_formula_env = TRUE)
  info <- attr(rv, "assessment_provenance")
  expect_identical(info$database_key, db$database_key)
  expect_identical(info$recipe_options, list(smith_sound = FALSE))
  expect_error(translate_assessment(id, db, juveniles = NA), "TRUE or FALSE")
  expect_error(translate_assessment(id, db, smith = TRUE), "named options")
  expect_error(translate_assessment("nefsc_scup_2015", db, juveniles = TRUE), "named options")
})

test_that("translations can be updated without refitting or changing the original", {
  db <- cod_translation_data()
  cod <- translate_assessment(db$assessments$assessment_id, db)
  trial <- update(cod, F_settings = list(process = "cor_rw"),
    R_settings = list(process = "ar1", mu_form = ~ 1))
  expect_s3_class(trial, "tam_translation")
  expect_identical(trial$data, cod$data)
  expect_identical(trial$F_settings$mean_ages, 5:14)
  expect_identical(trial$F_settings$process, "cor_rw")
  expect_identical(cod$F_settings$process, "rw")
  expect_identical(trial$R_settings$process, "ar1")
  expect_identical(attr(trial, "assessment_provenance"), attr(cod, "assessment_provenance"))
  expect_error(update(cod, unknown = 1), "unique named")
  expect_error(update(cod, F_settings = list(unknown = 1)), "Unknown")
  expect_error(fit_translation(cod, database = db), "already contains")
})

test_that("unregistered translations and incompatible inputs fail before fitting", {
  db <- cod_translation_data()
  id <- db$assessments$assessment_id
  expect_error(fit_translation("../unknown"), "registered")
  expect_error(translate_assessment(id, list()), "SAIO")
  expect_error(translate_assessment(id, db, database_dir = "other"), "either")
  db$inputs$value[db$inputs$unit == "fish_sampled" & db$inputs$age == 14] <- 1
  expect_error(translate_assessment(id, db), "Smith Sound")
  db <- cod_translation_data()
  db$outputs <- db$outputs[db$outputs$assessment_id != id, ]
  expect_error(translate_assessment(id, db), "Mbar")
})
