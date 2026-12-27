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
    rows(grid, "catch_weight", "weight_at_age", "kg/fish", 3),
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
  expect_type(registry$blocked, "logical")
  expect_false(anyNA(registry$blocked))
  expect_false("status" %in% names(registry))
  expect_true(registry$blocked[registry$assessment_id == "nefsc_cod_georges_bank_2024"])
  registry <- registry[!registry$blocked, ]
  for (i in seq_len(nrow(registry))) {
    recipe <- tinyAM:::.load_translation(registry[i, ])
    expect_true(is.function(recipe$translate))
    expect_true(is.null(recipe$comparison) || is.function(recipe$comparison))
    expect_true(is.null(recipe$warm_start) || is.function(recipe$warm_start))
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
  expect_true(all(subset(cod$data$weight, type == "stock")$obs == 2))
  expect_true(all(subset(cod$data$weight, type == "catch")$obs == 3))
  incomplete <- db
  incomplete$inputs <- subset(db$inputs, type != "catch_weight" | year != 1999)
  expect_error(translate_assessment(id, database = incomplete), "catch weight.*grid")
  expect_equal(nrow(cod$data$catch), 57 * 13)
  expect_equal(unique(cod$data$pop_covariates$M_assumption), 0.3)
  index <- cod$data$index
  expect_true(all(index$samp_time[index$survey == "DFO fall RV survey"] == 0.75))
  expect_equal(index$obs[index$survey == "Smith Sound acoustic survey"], c(12.5, 37.5))
  expect_equal(nlevels(index$q_key), 7)
  expect_output(print(cod), "Northern cod")
  expect_output(print(cod), "fixture")
  expect_true(all(names(cod) %in% names(formals(fit_tam))))
})

test_that("tiers are mutually exclusive and preliminary fitting requires explicit selection", {
  curated <- list_translations("curated")
  preliminary <- list_translations("preliminary")
  expect_length(intersect(curated$assessment_id, preliminary$assessment_id), 0L)
  overlaps <- c("dfo_cod_2j3kl_2025", "afsc_pollock_goa_2024",
    "ices_bluewhiting_northeast_atlantic_2026", "ices_cod_north_sea_2025",
    "ices_norway_pout_north_sea_2026_benchmark")
  expect_true(all(overlaps %in% curated$assessment_id[!curated$blocked]))
  expect_error(translate_assessment(overlaps[1], tier = "preliminary"), "curated")
  id <- "ices_haddock_iceland_2026"
  expect_error(fit_translation(id), "preliminary")
  expect_error(fit_translation(id, tier = "preliminary", database = list()), "SAIO")
  expect_error(translate_assessment("nefsc_cod_georges_bank_2024", tier = "preliminary"),
    "original catch/survey age inputs", class = "tinyAM_source_blocked")
  expect_error(list_translations("invalid"), "arg")
})

test_that("blocked assessments explain the source limitation without loading data", {
  entries <- subset(list_translations(), blocked)
  local_mocked_bindings(.translation_database = function(...) stop("Unexpected database read"))
  for (i in seq_len(nrow(entries))) {
    entry <- entries[i, ]
    block <- tinyAM:::.translation_block(entry)
    expect_true(block$stage %in% c("translation", "source_readiness"))
    expect_true(startsWith(block$background[1L], "### "))
    expect_false(any(grepl("<!-- stage:", block$background, fixed = TRUE)))
    expect_true(nzchar(block$reason))
    expect_error(translate_assessment(entry$assessment_id, tier = entry$tier),
      class = "tinyAM_source_blocked")
  }
})

test_that("blocked notes require a supported diagnostic stage and reason", {
  entry <- list(assessment_id = "example")
  note <- c("### Example", "", "<!-- stage: unknown -->", "The age data are missing.")
  local_mocked_bindings(.translation_note = function(entry) note)
  expect_error(tinyAM:::.translation_block(entry), "diagnostic stage")
  note <- c("### Example", "", "<!-- stage: translation -->")
  expect_error(tinyAM:::.translation_block(entry), "Supply a reason")
})

test_that("a duplicate in another tier is rejected before filtering", {
  record <- list_translations("curated")[1, ]
  path <- tempfile(fileext = ".csv")
  on.exit(unlink(path))
  utils::write.csv(rbind(record, transform(record, tier = "preliminary")), path, row.names = FALSE)
  expect_error(tinyAM:::.read_translation_registry(path, "curated"), "exactly once")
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
  expect_error(translate_assessment(id, db, smith_sound = NA), "TRUE or FALSE")
  expect_error(translate_assessment(id, db, smith = TRUE), "named options")
  expect_error(translate_assessment("nefsc_scup_2015", db, smith_sound = TRUE), "named options")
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
  expect_error(fit_translation(cod, tier = "preliminary"), "already records")
})

test_that("SAIO bin types are restored only after selecting the stock", {
  db <- cod_translation_data()
  db$assessments$assessment_id <- "a"
  db$inputs <- data.frame(assessment_id = c("a", "a", "b"), age = c(1, 2, 1.5),
    length_bin = c("10", "20", "30+"), weight_bin = c("0.5", "2", "large"))
  a <- tinyAM:::.translation_record(db, "a")$inputs
  expect_identical(a$age, 1:2)
  expect_identical(a$length_bin, c(10L, 20L))
  expect_identical(a$weight_bin, c(0.5, 2))
  expect_identical(tinyAM:::.translation_inputs(db$inputs), db$inputs)
})

test_that("the southern Gulf cod warm start respects edits and explicit starting values", {
  db <- cod_translation_data()
  spec <- translate_assessment(db$assessments$assessment_id, db)
  entry <- subset(list_translations(), assessment_id == "dfo_cod_4t4vn_2019")
  attr(spec, "warm_start") <- tinyAM:::.load_translation(entry)$warm_start
  spec <- update(spec, M_settings = list(process = "rw"))
  processes <- character()
  converged <- TRUE
  local_mocked_bindings(fit_tam = function(M_settings, start_par = NULL, ...) {
    processes <<- c(processes, M_settings$process)
    list(is_converged = converged, sdrep = list(marker = 3), start = start_par)
  })
  expect_identical(fit_translation(spec)$start, list(marker = 3))
  expect_identical(processes, c("iid", "rw"))
  expect_identical(fit_translation(spec, start_par = list(marker = 5))$start, list(marker = 5))
  expect_null(fit_translation(spec, M_settings = list(process = "iid"))$start)
  expect_identical(processes, c("iid", "rw", "rw", "iid"))
  converged <- FALSE
  expect_error(fit_translation(spec), class = "tinyAM_warm_start_failed")
})

test_that("recipe warnings reach both fitting paths only for non-finite SSB limits", {
  db <- cod_translation_data()
  id <- db$assessments$assessment_id
  recipe <- tinyAM:::.load_translation(tinyAM:::.translation_entry(id, "curated"))
  recipe$ssb_warning <- "Check the SSB uncertainty."
  upper <- c(1, Inf)
  local_mocked_bindings(
    .load_translation = function(entry) recipe,
    fit_tam = function(...) list(pop = list(ssb = data.frame(upr = upper)))
  )
  spec <- translate_assessment(id, database = db)
  expect_warning(fit_translation(id, database = db), class = "tinyAM_ssb_uncertainty")
  expect_warning(fit <- fit_translation(spec), class = "tinyAM_ssb_uncertainty")
  expect_identical(attr(fit, "ssb_warning"), recipe$ssb_warning)
  upper <- c(1, 2)
  expect_no_warning(fit <- fit_translation(spec))
  expect_null(attr(fit, "ssb_warning"))
})

test_that("an ID builds a reusable reference from official estimates without fitting", {
  db <- cod_translation_data()
  id <- db$assessments$assessment_id
  db$assessments$terminal_year <- 2024L
  db$assumptions <- data.frame(assessment_id = id, setting = "recruitment_age", value = "2")
  db$outputs <- data.frame(
    assessment_id = id, year = 1968L, age = c(NA, 2:14), age_group = NA_character_,
    type = c("mortality", rep("population", 13)),
    measure = c("Mbar", rep("numbers_at_age", 13)), value = c(0.2, 1:13),
    unit = c("per year", rep("thousand fish", 13)),
    se = NA_real_, lwr = NA_real_, upr = NA_real_
  )
  local_mocked_bindings(fit_tam = function(...) stop("Unexpected fit"))
  ref <- make_tam_ref(id, database = db)
  expect_s3_class(ref, "tam_ref")
  expect_null(ref$comparisons)
  expect_null(ref$opt)
  expect_identical(ref$assessment_provenance$assessment_id, id)
  expect_equal(ref$pop$recruitment$est[1], 1)
  expect_equal(ref$pop$abundance$est[1], sum(1:13))
  expect_equal(ref$pop$ssb$est[1], sum(1:13) * 2 * 0.5)
  expect_true(all(is.na(ref$pop$ssb$est[-1])))
  expect_error(make_tam_ref(id, tier = "preliminary"), "curated")
  expect_error(make_tam_ref("nefsc_cod_georges_bank_2024", tier = "preliminary"),
    class = "tinyAM_source_blocked")
  expect_error(make_tam_ref(id, db, database_dir = "other"), "either")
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
