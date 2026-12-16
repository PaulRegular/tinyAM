## fit_tam ----

testthat::skip_if_not_installed("RTMB")
testthat::skip_if_not(exists("cod_obs"), "cod_obs not available")
testthat::skip_if(is.null(default_fit), "default_fit unavailable")

set.seed(1)

test_that("fit_tam runs on a cod dataset and returns expected structure", {
  fit <- default_fit

  # Structure
  expect_type(fit, "list")
  expect_s3_class(fit, "tam_fit")
  expect_named(
    fit,
    c(
      "call", "dat", "obj", "opt", "rep", "sdrep", "obs_pred", "pop", "rec", "is_converged",
      "fixed_par", "random_par", "refit_args", "grad_tol", "diagnostics",
      "sdreport_error", "gradient", "parameter_values", "parameter_map", "bounds"
    ),
    ignore.order = TRUE
  )

  # Optimizer status
  expect_true(is.finite(fit$opt$objective))
  expect_true(fit$opt$objective > 0)
  expect_true(is.list(fit$rep))
  expect_s3_class(fit$sdrep, "sdreport")

  # Reported matrices have expected dims
  expect_equal(dim(fit$rep$F), c(length(YEARS), length(AGES)))
  expect_equal(dim(fit$rep$M), c(length(YEARS), length(AGES)))
  expect_equal(dim(fit$rep$Z), c(length(YEARS), length(AGES)))
  expect_equal(length(fit$rep$S_total), length(YEARS))
  expect_equal(fit$grad_tol, 0.1)
})


test_that("check_tam detects a fit with a failed Hessian check", {
  # A particular process combination need not fail under every initializer.
  bad_fit <- default_fit
  bad_fit$sdrep$pdHess <- FALSE
  expect_false(check_tam(bad_fit)$is_converged)
})

test_that("fit_tam works when a survey does not provide an index for all ages", {
  obs <- cod_obs
  sub_ages <- 2:10
  obs$index <- obs$index[obs$index$age %in% sub_ages, ]
  fit <- update(
    default_fit,
    data = obs,
    F_settings = list(process = "cor_ar1", mu_form = ~1),
    silent = TRUE
  )
  expect_equal(range(fit$obs_pred$index$age), range(sub_ages))
})


test_that("fit_tam objective is unaffected by projections", {
  fit <- update(
    default_fit,
    proj_settings = list(n_proj = 20, n_mean = 20, F_mult = 1),
    start_par = as.list(default_fit$sdrep, "Estimate"),
    silent = TRUE
  )
  expect_equal(fit$opt$objective, default_fit$opt$objective, tolerance = 1e-6)

  is_proj <- fit$dat$obs_map$is_proj
  expect_true(all(is.na(fit$rep$log_obs[is_proj])))
  expect_true(all(is.finite(fit$rep$log_pred[is_proj])))
})

test_that("update can add arguments absent from the original call", {
  cl <- update(
    default_fit,
    years = 1983:2020,
    silent = TRUE,
    evaluate = FALSE
  )
  expect_true(is.call(cl))
  expect_identical(cl$silent, TRUE)
  expect_identical(cl$years, quote(1983:2020))
})

## fit_retro ----

test_that("fit_retro runs peels and returns stacked outputs", {
  fit <- evaluation_fit
  retros <- one_peel
  expect_true(is.list(retros))
  expect_true(all(c("obs_pred", "pop", "fits") %in% names(retros)))
  expect_true(all(retros$fold_diagnostics$is_converged))
  rf <- retros$fits[[1]][["2023"]]
  expect_s3_class(rf, "tam_fit")
  expect_true(is.list(rf$rep))
  expect_s3_class(rf$sdrep, "sdreport")
  expect_identical(rf$refit_args$data, fit$refit_args$data)
  expect_true(all(rf$dat$pop_data$year %in% rf$dat$years))
  expect_true(all(names(fit$dat$pop_data) %in% names(rf$dat$pop_data)))
})

test_that("fit_retro retains diagnostics when no fits converge", {
  fit <- evaluation_fit
  out <- suppressWarnings(fit_retro(fit, folds = 1, progress = FALSE, grad_tol = 1e-16))
  expect_s3_class(out, "tam_retro")
  expect_false(any(out$fold_diagnostics$is_converged))
  expect_length(out$pop, 0L)
})

test_that("fit_retro inherits grad_tol stored on the fit when omitted", {
  fit <- evaluation_fit
  fit$grad_tol <- 1e-16
  out <- suppressWarnings(fit_retro(fit, folds = 1, progress = FALSE))
  expect_false(any(out$fold_diagnostics$is_converged))
})


test_that("tam_fit summary and print methods provide structured output", {
  fit <- default_fit
  sum_fit <- summary(fit)

  expect_s3_class(sum_fit, "summary_tam_fit")
  expect_equal(sum_fit$convergence, check_tam(fit))

  expect_message(print(fit), "Numerical convergence: passed")
  expect_message(print(sum_fit), "Model structure:")

  expect_output(print(fit), "Coefficients:")
  expect_output(print(sum_fit), "Terminal year")
})


test_that("fit_hindcast projects one year beyond a successful peel", {
  hind <- fit_hindcast(evaluation_fit, folds = if (extended_tests) 4 else 1, progress = FALSE)
  peel <- hind$fits[[1]][["2023"]]
  expect_true(peel$is_converged)
  expect_equal(peel$dat$years[peel$dat$is_proj], 2024)
  expect_equal(max(peel$dat$years[!peel$dat$is_proj]), 2023)
})
