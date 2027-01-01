id <- "ices_herring_western_baltic_2026"
source_data <- read_assessment(id, database)
before <- source_data
full <- .prepare_stock(source_data)
assessment <- full

testthat::test_that("fixed M permits subsets and still requires complete selected ages", {
  fixed <- tinyAM:::.database_to_tam_M(id, source_data$inputs, years = 1991:1993, ages = 0:7)
  testthat::expect_equal(nrow(fixed$surface), 24L)
  testthat::expect_true(all(fixed$surface$age %in% 0:7))
  source_m <- subset(source_data$inputs, type == "M" & measure == "natural_mortality_at_age")
  testthat::expect_equal(
    fixed$surface$M_assumption,
    as.numeric(source_m$value[match(fixed$surface$age, source_m$age)])
  )
  for (ages in list(1:7, 2:5)) {
    selected <- tinyAM:::.database_to_tam_M(id, source_data$inputs, years = 1991:1993, ages = ages)
    testthat::expect_setequal(selected$surface$age, ages)
  }
  missing <- source_data$inputs[!(source_data$inputs$type == "M" & source_data$inputs$age == 3), ]
  testthat::expect_error(
    tinyAM:::.database_to_tam_M(id, missing, years = 1991:1993, ages = 0:7),
    "every requested age"
  )
  duplicate <- rbind(source_data$inputs, source_m[source_m$age == 3, ])
  testthat::expect_error(
    tinyAM:::.database_to_tam_M(id, duplicate, years = 1991:1993, ages = 0:7),
    "every requested age"
  )
  testthat::expect_error(
    tinyAM:::.database_to_tam_M(id, source_data$inputs, years = 1991:1993, ages = 0:9),
    "every requested age"
  )

  annual <- source_m[rep(1L, 4), ]
  annual$age <- NA_real_
  annual$year <- 1990:1993
  annual$year_basis <- "calendar_year"
  annual$value <- c(.1, .2, .3, .4)
  selected <- tinyAM:::.database_to_tam_M(id, annual, years = 1991:1992, ages = 0:7)
  testthat::expect_equal(selected$surface$M_assumption, rep(c(.2, .3), 8))
  testthat::expect_error(tinyAM:::.database_to_tam_M(id, annual[annual$year != 1992, ],
    years = 1991:1992, ages = 0:7
  ), "every requested year")
})

testthat::test_that("observations select biology and retain older catch in the new plus age", {
  obs <- tinyAM:::.database_to_tam_obs(id, source_data$inputs,
    years = full$spec$years, ages = 0:4,
    surveys = c("HERAS", "GERAS", "N20", "IBTS/BITSQ1"), assumptions = source_data$assumptions
  )
  testthat::expect_true(tinyAM::check_tam_data(obs))
  for (component in names(obs)) testthat::expect_true(all(obs[[component]]$age %in% 0:4))
  testthat::expect_equal(nrow(obs$weight), 35L * 5L)
  old_plus <- subset(full$obs$catch, age >= 4)
  expected <- aggregate(obs ~ year, old_plus, sum)
  new_plus <- subset(obs$catch, age == 4)
  testthat::expect_equal(new_plus$obs, expected$obs[match(new_plus$year, expected$year)])
  testthat::expect_equal(sum(obs$catch$obs), sum(full$obs$catch$obs))
  testthat::expect_equal(aggregate(obs ~ year + survey, obs$index, sum),
    aggregate(obs ~ year + survey, full$obs$index, sum))
  older <- subset(source_data$inputs, type == "index" & measure == "numbers_at_age" & survey == "HERAS")[1:2, ]
  older$year <- 1991
  older$age <- 4:5
  older$value <- c(10, 20)
  with_older <- tinyAM:::.database_to_tam_obs(id, rbind(source_data$inputs, older),
    years = full$spec$years, ages = 0:4, surveys = c("HERAS", "GERAS", "N20", "IBTS/BITSQ1"),
    assumptions = source_data$assumptions
  )
  plus_index <- subset(with_older$index, year == 1991 & age == 4 & survey == "HERAS")
  testthat::expect_equal(
    plus_index$obs,
    subset(obs$index, year == 1991 & age == 4 & survey == "HERAS")$obs +
      sum(older$value * vapply(older$unit, tinyAM:::.translation_index_multiplier, numeric(1)))
  )
  testthat::expect_error(tinyAM:::.database_to_tam_obs(id, source_data$inputs,
    years = full$spec$years, ages = c(0, 2, 3)
  ), "consecutive")
  testthat::expect_identical(source_data, before)
})

reduced <- .prepare_stock(source_data, plus_age = 4L)
# In the 4+ sensitivity the estimated survival SD approaches zero. Use the
# deterministic limit for the dashboard and check the IID fit below.
fit <- tinyAM::fit_translation(reduced$spec, N_settings = list(process = "off"), silent = TRUE)

testthat::test_that("a reduced-age recipe fits and previews against the original assessment", {
  testthat::expect_identical(reduced$spec$ages, 0:4)
  testthat::expect_equal(reduced$comparison$age_plus_group, 4)
  testthat::expect_identical(reduced$spec$F_settings$mean_ages, 2:4)
  testthat::expect_identical(reduced$spec$N_settings$process, "iid")
  testthat::expect_identical(fit$dat$N_settings$process, "off")
  testthat::expect_error(.prepare_stock(source_data, plus_age = 6), "plus_age")
  testthat::expect_true(isTRUE(fit$is_converged))
  testthat::expect_true(isTRUE(fit$sdrep$pdHess))
  fit_before <- fit
  context_before <- assessment
  result <- .assessment_comparison(fit, assessment)
  testthat::expect_identical(result$ref$dat$ages, 0:4)
  for (metric in c("N", "F", "M")) {
    testthat::expect_equal(nrow(result$ref$pop[[metric]]), 35L * 5L)
    testthat::expect_true(all(result$ref$pop[[metric]]$age %in% 0:4))
  }
  n_source <- subset(source_data$outputs, type == "population" & measure == "numbers_at_age" & age >= 4)
  expected_n <- aggregate(value ~ year, n_source, sum)
  plus <- subset(result$ref$pop$N, age == 4)
  testthat::expect_equal(plus$est, expected_n$value[match(plus$year, expected_n$year)])
  testthat::expect_true(all(is.na(plus$se)))
  testthat::expect_true(all(is.na(plus$lwr)))
  testthat::expect_true(all(is.na(plus$upr)))
  for (metric in c("F", "M")) {
    wanted_measure <- if (metric == "F") "fishing_mortality_at_age" else "natural_mortality_at_age"
    mortality <- subset(source_data$outputs, type == "mortality" & measure == wanted_measure & age >= 4)
    n <- n_source$value[match(paste(mortality$year, mortality$age), paste(n_source$year, n_source$age))]
    expected <- tapply(
      seq_len(nrow(mortality)), mortality$year,
      function(i) weighted.mean(mortality$value[i], n[i])
    )
    plus <- subset(result$ref$pop[[metric]], age == 4)
    testthat::expect_equal(plus$est, as.numeric(expected[as.character(plus$year)]))
  }
  testthat::expect_true(all(is.finite(result$ref$pop$abundance$est)))
  testthat::expect_true(all(is.finite(result$ref$pop$ssb$est)))
  testthat::expect_true(any(attr(result$ref, "native_pop")$N$age == 8))
  testthat::expect_identical(fit, fit_before)
  testthat::expect_identical(assessment, context_before)
  testthat::expect_identical(source_data, before)

  html <- tempfile(fileext = ".html")
  preview <- .view_assessment(fit, assessment, output_file = html, open_file = FALSE)
  testthat::expect_true(file.exists(preview$dashboard_file))
  testthat::expect_gt(file.info(html)$size, 1000)
  unlink(html)
})

testthat::test_that("a reported group outside the fit is unavailable rather than partly compared", {
  grouped <- assessment
  grouped$comparison$comparison_age_groups <- list(N = list(`4+` = 4:5))
  result <- .assessment_comparison(fit, grouped)
  rows <- subset(result$differences, metric == "N")
  testthat::expect_true(all(rows$comparison_status == "unavailable"))
  testthat::expect_true(all(is.na(rows$percent_difference)))
  testthat::expect_true(all(grepl("outside the fitted age range", rows$reason)))
  duplicate <- grouped
  duplicate$comparison$comparison_age_groups <- list(N = list(`3+` = 3:4, `4+` = 4:5))
  testthat::expect_error(.assessment_comparison(fit, duplicate), "distinct fitted ages")
})

testthat::test_that("a direct reduced-age fit can reuse the original full-age observations", {
  direct <- tinyAM::fit_translation(full$spec, ages = 0:4, F_settings = list(mean_ages = 2:4), silent = TRUE)
  testthat::expect_true(isTRUE(direct$is_converged))
  testthat::expect_true(isTRUE(direct$sdrep$pdHess))
  testthat::expect_identical(direct$dat$N_settings$process, "iid")
  testthat::expect_equal(direct$opt$objective, fit$opt$objective, tolerance = 1e-6)
  comparison <- .assessment_comparison(direct, assessment)
  testthat::expect_identical(comparison$ref$dat$ages, 0:4)
  testthat::expect_true(all(comparison$ref$pop$N$age %in% 0:4))
  testthat::expect_true(all(is.finite(comparison$ref$pop$abundance$est)))
  testthat::expect_identical(direct$refit_args$data, full$obs)
  testthat::expect_identical(source_data, before)
})

cat("Age-subset translation and dashboard tests passed.\n")
