annual_covariate_input <- function() {
  d <- cod_obs
  z <- d$index
  z$temperature <- 3 + sin(z$year)
  z$temperature_sd <- 0.1
  z$temperature[z$year == 2002] <- NA_real_
  d$index <- z
  d
}

test_that("annual covariates retain unique observations, missing years and unobserved forecasts", {
  settings <- list(temperature = list(process = "ar1", process_scale = "log", phi = -0.25, sd = 0.3))
  d <- annual_covariate_input()
  null <- prepare_tam(d, years = 2000:2005, ages = 2:6, covariate_settings = settings,
    proj_settings = list(n_proj = 2))
  s <- null$covariates$temperature
  expect_identical(s$source, "index")
  expect_equal(s$obs, c(3 + sin(2000:2001), NA, 3 + sin(2003:2005), NA, NA))
  expect_equal(s$y, log(s$obs))
  expect_equal(s$se, 0.1 / s$obs)
  par <- make_par(null)
  expect_named(par[[s$state_par]], as.character(2000:2007))
  expect_true(s$mean_par %in% names(par))
  expect_false(any(c(s$sd_par, s$phi_par, "beta_cov") %in% names(par)))
  shared <- prepare_tam(d, years = 2000:2005, ages = 2:6, covariate_settings = settings,
    R_settings = list(mu_form = ~ temperature),
    M_settings = list(mu_form = ~ 0 + log(temperature)),
    index_settings = list(q_form = ~ q_block + for_survey("Fall 2J3KL", ~ 0 + temperature)))
  pars <- make_par(shared)
  expect_named(pars$beta_cov, c("R:temperature", "M:log(temperature)",
    "q:survey[Fall 2J3KL]:temperature"))
  expect_identical(shared$covariates$temperature$obs, s$obs[1:6])
  expect_equal(shared$covariate_terms$M[[1]]$year, match(shared$pop_data$year, shared$years))
  expect_equal(shared$covariate_terms$q[[1]]$rows, which(shared$obs$index$survey == "Fall 2J3KL"))
})

test_that("annual covariate data and supported formula uses are checked", {
  d <- annual_covariate_input()
  prep <- function(data = d, process = "rw", ..., settings = list()) prepare_tam(data,
    years = 2000:2005, ages = 2:6, ...,
    covariate_settings = list(temperature = c(list(process = process), settings)))
  missing_sd <- d
  missing_sd$index$temperature_sd <- NULL
  expect_error(prep(missing_sd), "temperature_sd")
  partial <- d
  partial$index$temperature_sd[partial$index$year == 2000] <- NA_real_
  expect_error(prep(partial), "finite")
  inconsistent <- d
  i <- which(inconsistent$index$year == 2000)[1L]
  inconsistent$index$temperature[i] <- 13
  expect_error(prep(inconsistent), "agree within each year")
  duplicate <- d
  duplicate$catch$temperature <- 5
  expect_error(prep(duplicate), "exactly one")
  expect_error(prep(settings = list(sd = 0)), "positive")
  expect_error(prep(settings = list(phi = 1)), "AR1")
  expect_error(prep(settings = list(mean = 4)), "initial level")
  expect_error(prep(M_settings = list(mu_form = ~ log(temperature))), "process_scale")
  expect_error(prep(R_settings = list(mu_form = ~ I(temperature^2))), "additive")
  expect_error(prep(index_settings = list(sd_form = ~ temperature)), "unavailable")
  expect_error(prep(M_settings = list(mu_form = ~density_dependent(temperature / B_total))), "process_scale")
  expect_error(prep(F_settings = list(mu_form = ~density_dependent(B_total))), "M_settings")
  const <- prep()
  par <- make_par(const)
  expect_length(par$cov_state_temperature, 5L)
  expect_true(all(c("cov_mean_temperature", "log_cov_sd_temperature") %in% names(par)))
})

test_that("January biomass terms skip initialization and survey density reproduces q_power", {
  d <- annual_covariate_input()
  args <- list(data = d, years = 2000:2005, ages = 2:6)
  settings <- list(temperature = list(process = "rw", process_scale = "log"))
  ratios <- do.call(prepare_tam, c(args, list(covariate_settings = settings,
    M_settings = list(mu_form = ~ 0 + density_dependent(temperature / B_total)))))
  term <- ratios$covariate_terms$M[[1]]
  expect_identical(term$kind, "ratio")
  expect_identical(term$rows, which(ratios$pop_data$year > 2000))
  density <- do.call(prepare_tam, c(args, list(M_settings = list(mu_form = ~ 0 + density_dependent(B_total)))))
  expect_identical(density$covariate_terms$M[[1]]$label, "M:density_dependent(B_total)")
  anchored <- suppressWarnings(do.call(prepare_tam, c(args, list(
    M_settings = list(mu_form = ~ density_dependent(B_total), mu_supplied = ~ I(.3))))))
  free <- do.call(prepare_tam, c(args, list(
    M_settings = list(mu_form = ~ density_dependent(B_total), mu_supplied = NULL))))
  expect_equal(ncol(anchored$M_modmat), 0L)
  expect_equal(ncol(free$M_modmat), 1L)
  alias <- function(form) do.call(prepare_tam, c(args, list(index_settings = list(q_form = form))))
  a <- alias(~ q_block + q_power(N, by = q_block))
  b <- alias(~ q_block + density_dependent(N, by = q_block))
  expect_identical(a$q_power, b$q_power)
  expect_identical(unname(a$q_modmat), unname(b$q_modmat))
  p <- make_par(a)
  p$log_q_power[] <- log(0.65)
  expect_equal(nll_fun(p, a), nll_fun(p, b), tolerance = 1e-10)
})
