test_that("input validation reports success while preserving its logical return", {
  expect_message(expect_invisible(check_tam_data(cod_obs)), "Input data passed validation")
  expect_message(check_tam_data(cod_obs), "fleets: 1; surveys: 1")
  expect_silent(result <- check_tam_data(cod_obs, quiet = TRUE))
  expect_identical(result, TRUE)
  for (quiet in list(NA, 1, "yes", logical())) {
    expect_error(check_tam_data(cod_obs, quiet = quiet), "quiet.*TRUE or FALSE")
  }
  bad <- cod_obs
  bad$catch$obs[1] <- -1
  expect_error(check_tam_data(bad, quiet = TRUE), "non-negative")
})

test_that("validation summaries count fleet and survey identities", {
  d <- cod_obs
  d$catch <- rbind(transform(d$catch, fleet = "Trawl"), transform(d$catch, fleet = "Gillnet"))
  d$index <- rbind(transform(d$index, survey = "RV"), transform(d$index, survey = "Sentinel"))
  expect_message(check_tam_data(d), "fleets: 2; surveys: 2")
  expect_silent(as_tam_data(d))
  expect_silent(make_tam_data(d$catch, d$index, d$weight, d$maturity))
})

test_that("dashboard arguments are checked before Pandoc", {
  local_mocked_bindings(pandoc_available = function() stop("Unexpected Pandoc lookup"))
  expect_error(vis_tam(default_fit, background = NA_character_), "background")
  expect_error(vis_tam(default_fit, interval = 1), "interval")
  expect_error(vis_tam(default_fit, open_file = NA), "open_file")
  expect_error(vis_tam(default_fit, output_file = tempdir()), "output_file")
  expect_error(vis_tam(default_fit, process_seed = -1), "process_seed")
  expect_error(vis_tam(default_fit, residual_seed = .5), "residual_seed")
  expect_error(vis_tam(default_fit, render_args = list(quiet = TRUE, quiet = TRUE)), "unique")
  expect_error(vis_tam(default_fit, render_args = list(envir = globalenv())), "envir")
})

test_that("dashboard rendering checks Pandoc before writing output", {
  local_mocked_bindings(
    pandoc_available = function() FALSE,
    render = function(...) stop("Must not render")
  )
  file <- tempfile(fileext = ".html")
  expect_error(vis_tam(default_fit, output_file = file, open_file = FALSE),
    "Pandoc is required")
  expect_false(file.exists(file))
})
