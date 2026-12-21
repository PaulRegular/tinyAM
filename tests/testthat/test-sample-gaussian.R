test_that("Gaussian samples use the conditional precision and preserve matched state predictions", {
  fit <- evaluation_fit
  withr::local_seed(22L)
  before <- .Random.seed
  mode <- fit$parameter_values
  x <- sample_tam(fit, method = "mle-mvn", chains = 2, iter = 8, seed = 48)
  expect_identical(.Random.seed, before)
  expect_identical(fit$parameter_values, mode)
  expect_null(x$stanfit)
  expect_output(print(x), "16 independent")
  expect_identical(x$states, sample_tam(fit, method = "mle-mvn", chains = 2, iter = 8, seed = 48)$states)
  r <- .fitted_random_indices(fit)
  factor <- .precision_factor(fit$sdrep$jointPrecision[r, r, drop = FALSE])
  expected <- .with_diagnostic_seed(48L, mode[r] + .precision_perturbation(factor))
  expect_equal(unname(x$states[1, 1, ]), unname(expected))
  expect_equal(residuals(fit, draws = x, iteration = 1, chain = 1)$residual,
    residuals(fit, method = "mle-mvn", residual_seed = 48)$residual)

  a <- tidy_tam(Gaussian = x, Mode = fit, residual_seed = 11L, process_residuals = FALSE)
  b <- tidy_tam(Mode = fit, Gaussian = x, residual_seed = 11L, process_residuals = FALSE)
  for (type in c("catch", "index")) {
    d <- a$obs_pred[[type]]
    expect_identical(unique(d$model), c("Gaussian", "Mode"))
    expect_equal(d$quantile_res[d$model == "Gaussian"],
      with(b$obs_pred[[type]], quantile_res[model == "Gaussian"]))
    expect_equal(d$pred[d$model == "Gaussian"], apply(x$predictions[[type]], 3, median))
    expect_false(any(is.finite(d$std_res[d$model == "Gaussian"])))
  }
  expect_error(sample_tam(fit, method = "mle-mvn", warmup = 1), "warmup")
  expect_error(sample_tam(fit, method = "mle-mvn", control = list(adapt_delta = .9)), "controls")
  bad <- x
  bad$source$obs[1] <- 999
  expect_error(residuals(fit, draws = bad), "same fitted")
  bad <- x
  dimnames(bad$states)[[3L]] <- rev(dimnames(bad$states)[[3L]])
  expect_error(residuals(fit, draws = bad), "order")
  fit$sdrep$jointPrecision <- NULL
  expect_error(sample_tam(fit, method = "mle-mvn"), "precision")
})
