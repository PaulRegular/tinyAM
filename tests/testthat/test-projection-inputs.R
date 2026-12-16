test_that("sparse projection rows do not extend historical input requirements", {
  x <- cod_obs
  x$index$is_proj <- FALSE
  row <- transform(x$index[1, ], year = 2026, obs = NA_real_, is_proj = TRUE)
  x$index <- rbind(x$index, row)
  expect_true(check_tam_data(x, quiet = TRUE))
  expect_s3_class(as_tam_data(x), "tam_data")
  expect_equal(.historical_inputs(x)$index, cod_obs$index)
  i <- nrow(x$index)
  x$index$obs[i] <- 0
  expect_error(check_tam_data(x), "obs to NA")
  x$index$obs[i] <- NA_real_
  x$index$samp_time[i] <- 1.01
  expect_error(check_tam_data(x), "samp_time")
  x$index$samp_time[i] <- NA_real_
  x$index$survey <- as.character(x$index$survey)
  x$index$survey[i] <- "Unknown"
  expect_error(check_tam_data(x), "historical combinations")
  x$index$is_proj[i] <- NA
  expect_error(check_tam_data(x), "is_proj")
  x$index$is_proj <- 0
  expect_error(check_tam_data(x), "is_proj")
})

test_that("future biological inputs keep the historical keys and bounds", {
  x <- sim_cod_obs
  x$weight$is_proj <- FALSE
  row <- transform(x$weight[1, ], year = max(x$weight$year) + 1, is_proj = TRUE)
  x$weight <- rbind(x$weight, row)
  expect_true(check_tam_data(x, quiet = TRUE))
  x$weight <- rbind(x$weight, row)
  expect_error(check_tam_data(x), "Duplicate projection")
  x$weight <- sim_cod_obs$weight
  x$maturity$is_proj <- FALSE
  x$maturity <- rbind(x$maturity, transform(x$maturity[1, ], obs = 1.2, is_proj = TRUE))
  expect_error(check_tam_data(x), "between 0 and 1")
})
