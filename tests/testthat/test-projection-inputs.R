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

test_that("future inputs require explicit horizons and supported predictor rows", {
  x <- cod_obs
  x$pop_covariates$temperature <- sin(x$pop_covariates$year)
  x$pop_covariates$is_proj <- FALSE
  row <- transform(subset(x$pop_covariates, year == 2025 & age == 3), year = 2026,
    temperature = 4, is_proj = TRUE)
  x$pop_covariates <- rbind(x$pop_covariates, row)
  expect_error(prepare_tam(x), "positive proj_settings")
  expect_error(prepare_tam(x, years = 2000:2010, proj_settings = list(n_proj = 2)), "2011-2012")
  expect_warning(d <- prepare_tam(x, ages = 2:6, proj_settings = list(n_proj = 2),
    M_settings = list(mu_supplied = ~ I(exp(temperature)))), "outside the historical range")
  expect_equal(subset(d$pop_data, age == 3 & is_proj)$temperature, c(4, sin(2025)))
  expect_equal(as.numeric(d$log_mu_supplied_m[d$pop_data$is_proj & d$pop_data$age == 3]), c(4, sin(2025)))
  expect_error(prepare_tam(x, ages = 4:6, proj_settings = list(n_proj = 1)), "modeled row")
  expect_error(prepare_tam(x, proj_settings = list(n_proj = 1),
    covariate_settings = list(temperature = list(process = "rw"))), "latent covariates")
})

test_that("maturity and weight overrides are sparse and retain native ages in a plus group", {
  x <- cod_obs
  x$maturity$spawn_time <- 0.1
  x$maturity$is_proj <- x$weight$is_proj <- FALSE
  x$maturity <- rbind(x$maturity,
    transform(x$maturity[1, ], year = 2026, age = 3, obs = 0.4, spawn_time = NA_real_, is_proj = TRUE),
    transform(x$maturity[1, ], year = 2026, age = 9, obs = 0.7, spawn_time = 0.6, is_proj = TRUE))
  x$weight <- rbind(x$weight,
    transform(x$weight[1, ], year = 2026, age = 9, obs = 2.4, is_proj = TRUE))
  d <- prepare_tam(x, years = 2015:2025, ages = 2:6, proj_settings = list(n_proj = 2))
  expect_equal(d$P["2026", "3"], 0.4)
  expect_equal(d$P["2027", "3"], mean(subset(x$maturity, age == 3 & year %in% 2023:2025)$obs))
  expect_equal(d$spawn_time["2026", "3"], 0.1)
  expect_equal(d$P_plus_input["2026", "9"], 0.7)
  expect_equal(d$W_plus_input["2026", "9"], 2.4)
  expect_equal(d$spawn_time_plus["2026", "9"], 0.6)
  text <- paste(.model_description_projections(d)$prose, collapse = " ")
  expect_match(text, "supply projection rows")
  expect_match(text, "terminal selectivity")
  expect_match(paste(.model_structure_spec(d)$cards$ssb, collapse = " "), "Supplied projection rows")
})

test_that("future survey inputs can restore a survey absent in the terminal year", {
  x <- cod_obs
  x$index <- subset(x$index, year < 2025 | age != 3)
  x$index$is_proj <- FALSE
  x$index <- rbind(x$index, transform(subset(x$index, year == 2024 & age == 3),
    year = 2026, obs = NA_real_, samp_time = 0.35, is_proj = TRUE))
  d <- prepare_tam(x, years = 2015:2025, ages = 2:6, proj_settings = list(n_proj = 2))
  expect_equal(subset(d$obs$index, is_proj & age == 3)$samp_time, 0.35)
  expect_true(all(!d$is_observed[d$obs_map$is_proj]))
})

test_that("a catch predictor can change observation SD without changing projected F", {
  x <- cod_obs
  x$catch$p <- with(x$catch, (sin(year) + age) / 100)
  x$catch$is_proj <- FALSE
  x$catch <- rbind(x$catch, transform(subset(x$catch, year == 2025 & age == 3), year = 2026, obs = NA_real_,
    p = 0.17, is_proj = TRUE))
  expect_message(d <- prepare_tam(x, years = 2015:2025, ages = 2:20,
    F_settings = list(process = "off", mu_form = ~ p),
    catch_settings = list(sd_form = ~ 0, sd_supplied = ~ p),
    proj_settings = list(n_proj = 2, F_mult = c(1, 0.75))), "terminal selectivity")
  p <- make_par(d)
  p$log_mu_f[] <- c(-2, 1)
  r <- RTMB::MakeADFun(function(p) nll_fun(p, d), p, silent = TRUE)$report()
  expect_equal(as.numeric(r$F["2026", ]), as.numeric(r$F["2025", ]))
  expect_equal(as.numeric(r$F["2027", ]), 0.75 * as.numeric(r$F["2025", ]))
  expect_equal(exp(d$log_sd_catch_supplied[d$obs$catch$is_proj & d$obs$catch$age == 3]),
    c(0.17, (sin(2025) + 3) / 100))
})

test_that("changing future biology affects SSB without changing the historical objective", {
  x <- cod_obs
  x$maturity$is_proj <- FALSE
  row <- subset(x$maturity, year == 2025 & age == 4)
  x$maturity <- rbind(x$maturity, transform(row, year = 2026, obs = 1, is_proj = TRUE))
  run <- function(data) {
    d <- prepare_tam(data, years = 2015:2025, ages = 2:8, N_settings = list(process = "off"),
      proj_settings = list(n_proj = 2))
    p <- make_par(d)
    RTMB::MakeADFun(function(p) nll_fun(p, d), p, silent = TRUE)
  }
  base <- run(cod_obs)
  changed <- run(x)
  expect_equal(changed$fn(), base$fn())
  expect_equal(changed$gr(), base$gr())
  a <- base$report()
  b <- changed$report()
  expect_equal(b$F, a$F)
  expect_equal(b$N, a$N)
  increment <- a$N["2026", "4"] * a$W["2026", "4"] * (1 - a$P["2026", "4"])
  expect_gt(increment, 0)
  expect_equal(unname(b$S_total - a$S_total), c(rep(0, 11), increment, 0))
})

test_that("a fleet catch weight changes only its own projection input and respects the total target", {
  x <- sim_cod_obs
  x$weight$is_proj <- FALSE
  row <- subset(x$weight, year == 7 & age == 4 & type == "catch" & fleet == "Trawl")
  x$weight <- rbind(x$weight, transform(row, year = 8, obs = 1.2, is_proj = TRUE))
  d <- prepare_tam(x, years = 1:7, ages = 2:8, index_settings = list(q_form = ~ survey),
    proj_settings = list(n_proj = 1, catch = 1))
  p <- make_par(d)
  p$log_r0 <- log(1e5)
  p$log_r[] <- log(1e5)
  p$log_n[] <- log(1e4)
  r <- RTMB::MakeADFun(function(p) nll_fun(p, d), p, silent = TRUE)$report()
  expect_equal(r$W_catch_fleet["8", "4", "Trawl"], 1.2)
  expected <- mean(subset(x$weight, year %in% 5:7 & age == 4 & fleet == "Gillnet")$obs)
  expect_equal(r$W_catch_fleet["8", "4", "Gillnet"], expected)
  expect_equal(as.numeric(r$total_yield_pred[d$is_proj]), 1, tolerance = 1e-8)
})
