test_that("only ARIMA settings accept a nonseasonal annual order", {
  temporal <- list(process = "arima", order = c(1, 0, 1))
  d <- make_test_dat(years = 2000:2006, ages = 2:7,
    N_settings = temporal, R_settings = c(temporal, list(mu_form = ~ 1)),
    F_settings = c(temporal, list(mu_form = ~ logistic(age))), M_settings = temporal)
  for (name in c("N_settings", "R_settings", "F_settings", "M_settings")) {
    expect_identical(d[[name]]$order, c(1L, 0L, 1L))
    expect_error(do.call(make_test_dat, setNames(list(list(process = "arima")), name)),
                 "order must be")
    expect_error(do.call(make_test_dat, setNames(list(list(order = c(1, 0, 1))), name)),
                 "only to ARIMA")
  }
  for (bad in list(1, c(1, 0), c(1, 0, 1, 0), c(0, 2, 0), c(-1, 0, 1),
                   c(1.2, 0, 1), c(1, NA, 1), c(0, 1, Inf), matrix(1, 1, 3),
                   c("1", "0", "0"))) {
    expect_error(make_test_dat(N_settings = list(process = "arima", order = bad)),
                 "N_settings\\$order")
  }
  expect_error(make_test_dat(R_settings = list(process = "cor_arima", order = c(1, 0, 0))),
               "R_settings\\$process")
  expect_error(make_test_dat(F_settings = temporal), "mu_form is required")
  expect_error(make_test_dat(M_settings = list(process = "cor_arima", order = c(1, 0, 0))),
               "two active age states")
})

test_that("only historical process years inform the ARIMA order", {
  proj <- list(n_proj = 4, F_mult = 1)
  expect_error(make_test_dat(years = 2000:2003, proj_settings = proj,
    N_settings = list(process = "arima", order = c(2, 0, 0))), "4 historical process years")
  expect_error(make_test_dat(years = 2000:2003, proj_settings = proj,
    F_settings = list(process = "cor_arima", order = c(1, 1, 1))), "4 historical annual differences")
  expect_error(make_test_dat(years = 2000:2010, proj_settings = proj,
    M_settings = list(process = "arima", order = c(0, 0, 2), first_dev_year = 2008)),
    "4 historical process years")
  curve <- list(process = "arima", order = c(1, 0, 1), mu_form = ~ bh(ssb, lag = 3))
  expect_error(make_test_dat(years = 2000:2005, R_settings = curve, proj_settings = proj),
               "4 historical process years")
  curve$sd <- .4
  d <- make_test_dat(years = 2000:2005, R_settings = curve)
  expect_length(d$rec$historical, 3L)
})

test_that("integrated ARIMA checks mean effects on the differenced scale", {
  integrated <- list(process = "arima", order = c(0, 1, 1))
  expect_error(make_test_dat(N_settings = c(integrated, list(mu_form = ~ 1))), "cancel")
  expect_error(make_test_dat(F_settings = c(integrated, list(mu_form = ~ logistic(age)))), "cancel")
  expect_error(make_test_dat(M_settings = c(integrated, list(mu_form = ~ s(year)))), "smooths require")
  expect_warning(d <- make_test_dat(
    R_settings = integrated, F_settings = c(integrated, list(mu_form = ~ factor(age) + year))
  ), "time-invariant")
  expect_identical(colnames(d$F_modmat), "year")
  expect_equal(ncol(d$rec$matrix), 0L)
  expect_warning(.aic_warnings(list(dat = d, is_converged = TRUE)), "improper process")
})

test_that("fleet grouping shares ARMA coefficients independently of age correlation", {
  data <- cod_obs
  data$catch <- rbind(transform(data$catch, fleet = "Trawl", obs = obs * .6),
                      transform(data$catch, fleet = "Gillnet", obs = obs * .4))
  settings <- list(process = "cor_arima", order = c(1, 0, 1), mu_form = ~ 1,
                   cor_form = list(year = ~ fleet, age = ~ 1))
  d <- make_test_dat(data = data, F_settings = settings)
  expect_equal(d$F_cor$year$levels, d$fleets)
  expect_equal(d$F_cor$age$levels, "shared")
  settings$order <- c(0, 1, 0)
  settings$mu_form <- NULL
  d <- make_test_dat(data = data, F_settings = settings)
  expect_length(d$F_cor$year$levels, 0)
  expect_equal(d$F_cor$age$levels, "shared")
})

test_that("updates retain the ARIMA order until the user leaves the ARIMA family", {
  change <- list(process = "arima", order = c(0, 0, 1), mu_form = ~ factor(age))
  first <- update(default_fit, F_settings = change, evaluate = FALSE)
  fit <- default_fit
  fit$refit_args$F_settings <- first$F_settings
  keep <- update(fit, F_settings = list(process = "cor_arima"), evaluate = FALSE)
  expect_identical(keep$F_settings$order, change$order)
  replace <- update(fit, F_settings = list(order = c(2, 0, 0)), evaluate = FALSE)
  expect_identical(replace$F_settings$process, "arima")
  expect_identical(replace$F_settings$order, c(2, 0, 0))
  expect_identical(replace$F_settings$mu_form, change$mu_form)
  changed <- update(fit, F_settings = list(process = "iid"), evaluate = FALSE)
  expect_null(changed$F_settings$order)
  expect_identical(changed$F_settings$mu_form, change$mu_form)
})
