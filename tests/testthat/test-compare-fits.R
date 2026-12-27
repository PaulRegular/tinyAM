test_that("fitted comparisons pair historical estimates in a common unit", {
  # Use two different fitted models with projections.
  ref <- N_dev
  fit <- M_dev
  ssb <- ref$pop$ssb
  ref$pop$ssb$unit <- "kg"
  ref$pop$ssb$est <- ssb$est * 1000
  ref$pop$ssb <- ref$pop$ssb[rev(seq_len(nrow(ssb))), ]
  fit$pop$N$unit <- "fish"
  fit$pop$N$est <- fit$pop$N$est * 1000
  result <- compare_estimates(fit, reference = ref)
  rows <- result$differences
  expect_true(all(rows$comparison_status == "matched"))
  expect_equal(subset(result$summary, metric == "ssb")$n, sum(!ssb$is_proj))
  expect_true(all(rows$year %in% ssb$year[!ssb$is_proj]))
  annual <- subset(rows, metric == "ssb")
  expect_equal(annual$source, ssb$est[!ssb$is_proj])
  expect_equal(annual$tinyAM, fit$pop$ssb$est[!fit$pop$ssb$is_proj])
  expect_true(all(annual$unit == "tonnes"))
  n <- subset(rows, metric == "N")
  expect_true(all(n$unit == "thousand fish"))
  expect_equal(nrow(n), sum(!ssb$is_proj) * length(fit$dat$ages))
  ij <- cbind(match(n$year, fit$dat$years), match(n$age, fit$dat$ages))
  expect_equal(n$tinyAM, fit$rep$N[ij])
  expect_equal(ref$pop$ssb$est, rev(ssb$est * 1000))
})

test_that("percent differences use the named reference and omit zero denominators", {
  fit <- ref <- evaluation_fit
  fit$pop$ssb$est <- ref$pop$ssb$est * 1.5
  ref$pop$ssb$est[1] <- 0
  result <- compare_estimates(fit, ref)
  rows <- subset(result$differences, metric == "ssb")
  expect_true(is.na(rows$percent_difference[1]))
  expect_equal(rows$percent_difference[-1], rep(50, nrow(rows) - 1))
  expect_equal(subset(result$summary, metric == "ssb")$median_absolute_percent_difference, 50)
  expect_equal(subset(result$summary, metric == "ssb")$n, nrow(rows))
  expect_error(compare_estimates(fit, list()), "tam_ref")
  expect_error(compare_estimates(list(), fit), "tam_fit")
  fit$assessment_provenance <- list(assessment_id = "one")
  ref$assessment_provenance <- list(assessment_id = "two")
  expect_error(compare_estimates(fit, ref), "assessment_id")
})

test_that("one official reference pairs with each new candidate independently", {
  fit <- evaluation_fit
  n <- fit$pop$N
  outputs <- data.frame(assessment_id = "example", type = "population",
    measure = "numbers_at_age", year = n$year, age = n$age, value = n$est,
    unit = n$unit, age_group = "", se = NA_real_, lwr = NA_real_, upr = NA_real_)
  ref <- tinyAM:::.database_to_tam_ref("example", outputs, template = fit)
  expect_null(ref$comparisons)
  first <- subset(compare_estimates(fit, ref)$differences, metric == "N")
  fit$pop$N$est <- 2 * fit$pop$N$est
  second <- subset(compare_estimates(fit, ref)$differences, metric == "N")
  expect_gt(nrow(first), 1L)
  expect_equal(first$source, first$tinyAM)
  expect_equal(second$source, first$source)
  expect_equal(second$tinyAM, first$tinyAM * 2)
  expect_equal(second$percent_difference, rep(100, nrow(second)))
  grams <- fit
  grams$dat$obs$weight$unit <- "g/fish"
  grams$dat$W <- grams$dat$W * 1000
  biomass <- function(model) {
    subset(compare_estimates(model, ref)$differences, metric == "biomass")$source
  }
  expect_true(any(is.finite(biomass(fit))))
  expect_equal(biomass(grams), biomass(fit))
  grams$dat$obs$weight$unit <- "unknown"
  expect_true(all(is.na(biomass(grams))))
  grams$pop$N$unit <- NA_character_
  missing <- subset(compare_estimates(grams, ref)$summary, metric == "N")
  expect_identical(missing$comparison_status, "unavailable")
  expect_equal(missing$n, 0)
  ref$assessment_provenance <- list(database_release = "old")
  fit$assessment_provenance <- list(database_release = "new")
  expect_error(compare_estimates(fit, ref), "database_release")
})

test_that("fitted comparisons exclude projections from either model", {
  fit <- ref <- evaluation_fit
  ref$dat$is_proj[length(ref$dat$years)] <- TRUE
  fit$dat$is_proj[1] <- TRUE
  fit$dat$spawn_time[1, 1] <- 0.4
  rows <- tinyAM:::.compare_fitted_estimates(fit, ref)
  shared <- fit$dat$years[!fit$dat$is_proj & !ref$dat$is_proj]
  expect_equal(subset(rows, metric == "ssb")$year, shared)
  expect_setequal(rows$year, shared)
  ref$dat$is_proj <- !fit$dat$is_proj
  rows <- tinyAM:::.compare_fitted_estimates(fit, ref)
  expect_true(all(rows$comparison_status == "unavailable"))
})

test_that("fitted comparisons keep only equivalent ages and definitions", {
  fit <- ref <- evaluation_fit
  age <- max(fit$dat$ages)
  ref$dat$plus_ages <- c(fit$dat$plus_ages, max(fit$dat$plus_ages) + 1)
  rows <- tinyAM:::.compare_fitted_estimates(fit, ref)
  expect_true(all(subset(rows, metric == "N")$age < age))
  expect_equal(subset(rows, metric == "abundance")$comparison_status, "non_equivalent")
  expect_true(all(subset(rows, metric == "recruitment")$comparison_status == "matched"))

  ref <- fit
  ref$dat$ages <- ref$dat$ages[-1]
  rows <- tinyAM:::.compare_fitted_estimates(fit, ref)
  expect_match(subset(rows, metric == "recruitment")$reason, "Recruitment ages")

  ref <- fit
  ref$dat$F_settings$mean_ages <- ref$dat$ages[-1]
  ref$dat$spawn_time[1, 1] <- 0.5
  rows <- tinyAM:::.compare_fitted_estimates(fit, ref)
  expect_match(subset(rows, metric == "F_bar")$reason, "averaging ages")
  expect_match(subset(rows, metric == "ssb")$reason, "Spawning times")
  expect_true(all(subset(rows, metric == "M_bar")$comparison_status == "matched"))
})

test_that("fitted comparisons flag unresolved units and reject duplicate keys", {
  fit <- ref <- evaluation_fit
  ref$pop$biomass$unit <- "fish"
  ref$pop$ssb$unit <- NA_character_
  ref$pop$N <- NULL
  rows <- tinyAM:::.compare_fitted_estimates(fit, ref)
  missing <- subset(rows, comparison_status == "unavailable")
  expect_setequal(missing$metric, c("biomass", "ssb", "N"))
  expect_true(all(is.na(missing$source) & is.na(missing$tinyAM)))
  ref$pop$F <- rbind(ref$pop$F, ref$pop$F[1, ])
  expect_error(tinyAM:::.compare_fitted_estimates(fit, ref), "duplicate historical")
})
