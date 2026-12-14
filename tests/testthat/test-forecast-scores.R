test_that("MASE uses identical cases and handles zero baseline error", {
  d <- data.frame(obs = c(4, 8, 9), pred = c(3, 6, 7), baseline = c(2, 4, NA))
  expect_equal(compute_hindcast_mase(d, FALSE), 3 / 6)
  expect_equal(compute_hindcast_mase(d), sum(abs(log(c(4, 8)) - log(c(3, 6)))) / (2 * log(2)))
  d$baseline <- d$obs
  expect_true(is.na(compute_hindcast_mase(d)))
  expect_match(.score_forecasts(d)$mase_reason, "Zero persistence")
  expect_error(compute_hindcast_mase(data.frame()), "baseline")
})

test_that("persistence never looks beyond the forecast origin", {
  actual <- data.frame(year = c(2000, 2002, 2003, 2004), age = 2, survey = "S",
    obs = c(10, 20, 0, 100), is_proj = FALSE)
  pred <- data.frame(year = c(2004, 2004), age = 2, survey = "S",
    pred = c(30, 40), is_proj = TRUE, fold = c(2002, 2003), horizon = c(2, 1))
  d <- .forecast_pairs(pred, actual)
  expect_equal(d$baseline, c(20, 20))
  expect_equal(d$baseline_year, c(2002, 2002))
  expect_equal(d$baseline_gap, c(2, 2))
  expect_equal(nrow(d), 2L)
  expect_equal(compute_hindcast_rmse(d), sqrt(mean((log(d$obs) - log(d$pred))^2)))
})

test_that("survey aggregates sum arithmetic means, including sampled zeros", {
  actual <- expand.grid(year = 2000:2002, age = 1:2)
  actual$survey <- "S"; actual$obs <- c(6, 0, 0, 4, 0, 12); actual$is_proj <- FALSE
  p <- subset(actual, year >= 2001)
  p$pred <- c(0, 3, 2, 12); p$sd <- sqrt(2 * log(2))
  p$is_proj <- TRUE; p$fold <- p$year - 1; p$horizon <- 1
  result <- .index_score_tables(.forecast_pairs(p, actual), actual)
  expect_equal(result$aggregate$pred, c(4, 30))
  expect_equal(result$aggregate$obs, c(0, 12))
  expect_equal(result$aggregate$baseline, c(10, 0))
  expect_equal(result$aggregate$baseline_year, 2000:2001)
  score <- subset(result$scores, level == "aggregate")
  expect_equal(score$n, 2L)
  expect_equal(score$n_benchmark, 2L)
  expect_equal(score$MAE, 11)
  expect_equal(score$MASE, 1)
  expect_equal(score$scale, "natural")
  expect_equal(sum(subset(result$scores, level == "age" & horizon == 1 & scale == "log")$n), 1)
  age <- subset(result$scores, level == "age" & scale == "natural")
  expect_equal(age$n, c(2L, 2L))
  expect_equal(age$MAE, c(3, 8))
  expect_equal(age$MASE, c(1, 1))
  pooled <- subset(result$scores, level == "pooled_age")
  expect_equal(pooled$RMSE, 7)
  expect_equal(pooled$MAE, 5.5)
  expect_equal(pooled$n, 4L)
  expect_equal(pooled$n_benchmark, 4L)
  expect_equal(pooled$MASE, 1)

  partial <- subset(p, age == 1)
  result <- .index_score_tables(.forecast_pairs(partial, actual), actual)
  expect_equal(nrow(result$aggregate), 0L)
  expect_equal(subset(result$scores, level == "pooled_age")$n, 2L)
  actual$obs[actual$year == 2002 & actual$age == 1] <- NA_real_
  result <- .index_score_tables(.forecast_pairs(subset(p, year == 2002), actual), actual)
  expect_equal(nrow(result$aggregate), 0L)
  expect_equal(result$age_pairs$age, 2L)
})

test_that("pooled survey scores weight ages equally and scale by same-age benchmarks", {
  forecasts <- data.frame(model = "sam", survey = "S", unit = "fish", horizon = 1,
    age = c(1, 1, 2, 3), obs = c(0, 4, 5, 7), pred = c(1, 7, 9, 1))
  benchmark <- data.frame(survey = "S", unit = "fish", horizon = 1,
    age = c(1, 1, 2, 4), obs = c(4, 12, 5, 50), baseline = c(0, 4, 5, 1))
  result <- .score_index_ages(forecasts, benchmark)
  expect_equal(result$age$MAE, c(2, 4, 6))
  expect_equal(result$age$benchmark_MAE, c(6, 0, NA_real_))
  expect_equal(result$age$MASE, c(1/3, NA_real_, NA_real_))
  pooled <- result$pooled
  expect_equal(pooled$model, "sam")
  expect_equal(pooled$RMSE, sqrt((5 + 16 + 36) / 3))
  expect_equal(pooled$MAE, 4)
  expect_equal(pooled$benchmark_MAE, 3)
  expect_equal(pooled$MASE, 1)
  expect_equal(pooled$n, 4L)
  expect_equal(pooled$n_mase, 3L)
  expect_equal(pooled$n_benchmark, 3L)
  none <- .score_index_ages(forecasts, subset(benchmark, age == 4))$pooled
  expect_true(is.na(none$MASE))
  expect_equal(none$mase_reason, "No observed persistence pairs")
  zero <- .score_index_ages(forecasts, subset(benchmark, age == 2))$pooled
  expect_true(is.na(zero$MASE))
  expect_equal(zero$mase_reason, "Zero persistence error")
})

test_that("index means respect family-specific response scales", {
  d <- data.frame(family = c("lognormal", "delta_lognormal", "tweedie", "lognormal"),
    pred = c(5, 8, 3, 8), sd = sqrt(2 * log(2)),
    pred_mean = c(NA, 7, NA, 14))
  expect_equal(.forecast_index_mean(d), c(10, 7, 3, 14))
  d$sd <- NULL
  expect_equal(.forecast_index_mean(d), c(NA, 7, 3, 14))
})

test_that("survey-total MASE uses separate exact-year benchmarks by horizon", {
  actual <- data.frame(survey = "S", age = 1, year = 1998:2006, is_proj = FALSE,
    obs = c(1, 2, 5, NA, 9, 0, NA, 13, 23))
  pred <- data.frame(survey = "S", age = 1, year = c(2002, 2003, 2005),
    is_proj = TRUE, pred = c(1, 2, 8), sd = 0, horizon = c(1, 2, 2), fold = c(2001, 2001, 2003))
  windows <- data.frame(horizon = 1:2, first_year = 2002, last_year = 2006)
  result <- .index_score_tables(.forecast_pairs(pred, actual), actual, windows)
  score <- subset(result$scores, level == "aggregate")
  expect_equal(score$horizon, 1:2)
  expect_equal(score$n, c(1L, 2L))
  expect_equal(score$MAE, c(8, 3.5))
  expect_equal(score$n_benchmark, c(2L, 3L))
  expect_equal(score$benchmark_MAE, c(9.5, 7))
  expect_equal(score$MASE, c(8 / 9.5, 0.5))
  expect_equal(subset(result$benchmark, horizon == 2)$year, c(2000L, 2002L, 2005L))
  expect_equal(subset(result$benchmark, horizon == 2)$baseline, c(1, 5, 0))
  expect_true(is.na(subset(result$aggregate, year == 2003)$baseline))
  expect_equal(subset(result$age_benchmark, horizon == 2)$year, c(2000L, 2002L, 2005L))
  expect_equal(subset(result$age_benchmark, horizon == 2)$baseline, c(1, 5, 0))
  expect_true(is.na(subset(result$age_pairs, year == 2003)$baseline))
  pool <- subset(result$scores, level == "pooled_age")
  expect_equal(pool$MASE, score$MASE)

  none <- .score_index_series(result$aggregate, data.frame(), "aggregate")
  expect_true(all(is.na(none$MASE)))
  expect_equal(none$n_benchmark, c(0L, 0L))
  benchmark <- transform(result$benchmark, baseline = obs)
  zero <- .score_index_series(result$aggregate, benchmark, "aggregate")
  expect_true(all(is.na(zero$MASE)))
  expect_equal(zero$mase_reason, rep("Zero persistence error", 2))
})

test_that("composition scores retain zeros and exclude incomplete vectors", {
  actual <- expand.grid(year = 2000:2002, age = 1:3)
  actual$obs <- rep(c(0, 1, 2), each = 3); actual$is_proj <- FALSE
  p <- subset(actual, year == 2002); p$pred <- c(1, 1, 2)
  p$is_proj <- TRUE; p$fold <- 2001; p$horizon <- 1
  result <- .catch_compositions(.forecast_pairs(p, actual), actual, 1:3)
  expect_equal(result$pairs$obs, c(0, 1/3, 2/3))
  expect_equal(sum(result$pairs$pred), 1)
  expect_equal(result$mean_age$obs, 8/3)
  expect_equal(result$mean_age$pred, 9/4)
  expect_true(all(c("composition", "proportion", "mean_age") %in% result$scores$metric))
  actual$obs[actual$year == 2002 & actual$age == 1] <- NA
  expect_equal(nrow(.catch_compositions(.forecast_pairs(p, actual), actual, 1:3)$pairs), 0L)
})

test_that("overall MASE weights ages, surveys and horizons separately", {
  d <- data.frame(survey = c("A", "A", "B", "A", "B"), age = c(1, 2, 1, 1, 1),
    fold = 2000, horizon = c(1, 1, 1, 2, 2), obs = 1,
    pred = exp(-c(1, 3, 10, 4, 2)), baseline = exp(-1))
  d$year <- d$fold + d$horizon
  actual <- d; actual$is_proj <- FALSE
  x <- .index_score_tables(d, actual)$scores
  overall <- subset(x, level == "overall" & is.na(horizon))
  expect_equal(overall$MASE, mean(c(mean(c(2, 10)), mean(c(4, 2)))))
  expect_equal(overall$RMSE, sqrt(mean(c(1, 3, 10, 4, 2)^2)))
})

test_that("delta log scores and the zero Brier score use their own validation cases", {
  actual <- data.frame(year = rep(2000:2001, each = 6), age = rep(1:6, 2),
    survey = rep(c(rep("S", 5), "T"), 2), obs = c(rep(1, 6), 6, 0, NA, 0, 4, 4), is_proj = FALSE,
    family = c(rep("delta_lognormal", 5), "lognormal"))
  p <- subset(actual, year == 2001)
  p$is_proj <- TRUE
  p$fold <- 2000
  p$horizon <- 1
  p$pred <- c(2, 2, 2, 0, 2, 4); p$sd <- 0
  p$log_pred_positive <- log(rep(3, 6))
  p$p_zero <- c(.25, .4, .1, 1, .7, NA)
  p$is_structural <- p$age == 4
  matched <- .forecast_pairs(p, actual)
  scores <- .index_score_tables(matched, actual)$scores
  overall <- subset(scores, level == "overall" & is.na(horizon))
  expect_equal(overall$n, 3L)
  expect_equal(overall$RMSE, sqrt(mean(log(c(6/3, 4/3, 1))^2)))
  expect_equal(overall$MASE, mean(c(mean(log(c(6/3, 4/3)) / log(c(6, 4))), 0)))
  expect_equal(compute_hindcast_rmse(matched), overall$RMSE)
  expect_equal(compute_hindcast_rmse(.bind_rows(list(actual, p))), overall$RMSE)
  expect_equal(.index_score_tables(matched, actual)$aggregate$survey, "T")

  occurrence <- .occurrence_forecasts(matched)
  expect_equal(sort(occurrence$age), c(1, 2, 5))
  brier <- subset(.occurrence_score_table(occurrence, "survey"), level == "overall" & is.na(horizon))
  expect_equal(brier$n, 3L)
  expect_equal(brier$n_zero, 1L)
  expect_equal(brier$Brier, mean(c(.25^2, (1 - .4)^2, .7^2)))
})
