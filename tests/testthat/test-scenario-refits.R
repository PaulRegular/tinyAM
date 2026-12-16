test_that("updates retain future assumptions until projections are disabled", {
  data <- lapply(cod_obs, function(d) d[d$year <= 2024, ])
  data$weight$is_proj <- FALSE
  row <- subset(data$weight, year == 2024 & age == 4)
  data$weight <- rbind(data$weight, transform(row, year = 2025, obs = 0.7, is_proj = TRUE))
  fit <- update(evaluation_fit, data = data, proj_settings = list(n_proj = 1))
  changed <- update(fit, proj_settings = list(F_mult = 0.8))
  expect_equal(changed$rep$W["2025", "4"], 0.7)
  expect_identical(changed$refit_args$data, data)
  draws <- sim_tam(changed, n = 1, par_uncertainty = "none", progress = FALSE, seed = 12)
  expect_equal(subset(draws$W, is_proj & age == 4)$est, 0.7)
  expect_equal(subset(draws$S_total, is_proj)$est, unname(changed$rep$S_total[changed$dat$is_proj]))

  disabled <- update(fit, proj_settings = NULL)
  expect_false(any(disabled$dat$is_proj))
  expect_equal(max(disabled$refit_args$data$weight$year), 2024)
  call <- update(fit, proj_settings = list(n_proj = 0), evaluate = FALSE)
  expect_equal(max(eval(call$data)$weight$year), 2024)
  expect_identical(fit$refit_args$data, data)
})

test_that("retrospectives and hindcasts exclude supplied scenarios in every fold", {
  data <- lapply(cod_obs, function(d) d[d$year <= 2024, ])
  data$index$is_proj <- FALSE
  row <- subset(data$index, year == 2024 & age == 4)
  data$index <- rbind(data$index, transform(row, year = 2025, obs = NA_real_,
    samp_time = 0.1, is_proj = TRUE))
  scenario <- update(evaluation_fit, data = data, proj_settings = list(n_proj = 1))
  expect_equal(subset(scenario$dat$obs$index, is_proj & age == 4)$samp_time, 0.1)
  hind <- fit_hindcast(scenario, baseline = evaluation_fit, folds = 1,
    start_from_fit = FALSE, progress = FALSE)
  retro <- fit_retro(scenario, folds = 1, progress = FALSE)
  for (fold in c(hind$fits$scenario, retro$fits$scenario)) {
    expect_s3_class(fold, "tam_fit")
    expect_length(fold$dat$projection_inputs, 0)
    expect_equal(max(fold$refit_args$data$index$year), 2024)
    expect_true(all(fold$dat$obs$index$samp_time == 0.8))
  }
  expect_true(all(hind$fold_diagnostics$is_converged))
  expect_true(hind$comparable)
  expect_equal(hind$projection_controls$target[1], hind$projection_controls$target[2])
  pairs <- hind$forecast_pairs$index
  expect_gt(nrow(pairs), 0L)
  expect_equal(pairs$pred[pairs$model == "scenario"], pairs$pred[pairs$model == "baseline"])
  expect_identical(scenario$refit_args$data, data)
})
