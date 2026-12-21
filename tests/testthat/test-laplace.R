test_that("Laplace checks preserve fitted models and random streams across model lists", {
  fit <- evaluation_fit
  n <- length(fit$opt$par) + 15L
  old <- fit$obj$env$last.par.best
  old_mode <- fit$parameter_values
  withr::local_seed(239, .rng_kind = "L'Ecuyer-CMRG")
  state <- .Random.seed
  out <- check_laplace(fit, n = n, seed = 88)
  expect_identical(.Random.seed, state)
  expect_identical(fit$obj$env$last.par.best, old)
  expect_identical(fit$parameter_values, old_mode)
  expect_s3_class(out, "tam_laplace_check")
  expect_match(out$notes[1], "unpenalized")
  expect_equal(out$n_used + nrow(out$failures), n)
  expect_true(out$n_used > length(fit$opt$par))
  expect_equal(out$parameters$estimate, unname(fit$opt$par))
  expect_equal(out$parameters$se, unname(sqrt(diag(fit$sdrep$cov.fixed))))
  expect_identical(out$parameters$at_bound, unname(fit$diagnostics$active_bounds))
  expect_identical(colnames(out$marginal$scores), out$parameters$parameter)
  expect_false(anyDuplicated(out$parameters$parameter) > 0L)
  expect_output(suppressMessages(print(out)), "Marginal p-value")

  deterministic <- fit
  deterministic$obj <- list(env = list(.random = character()))
  many <- check_laplace(deterministic, Base = fit, seed = 88, n = n)
  expect_named(many, c("deterministic", "Base"))
  expect_identical(many$Base, out)
  expect_identical(many$deterministic$status, "not_applicable")
  expect_output(suppressMessages(print(many)), "Laplace approximation check")
  other <- check_laplace(model_list = list(Base = fit), seed = 89, n = n)
  expect_false(identical(other$Base$joint$scores, out$joint$scores))
  expect_identical(.Random.seed, state)
})

test_that("Laplace test uses paired usable scores and reports singular covariance", {
  scores <- cbind(a = c(-1, 1, NA, 2, 2), b = c(2, 3, NA, -2, -1))
  use <- complete.cases(scores)
  result <- .laplace_test(scores, use)
  # Compute the sample covariance of the four complete rows by hand.
  v <- matrix(c(6, -7, -7, 17), 2L) / 3
  mu <- c(1, .5)
  expect_equal(unname(result$bias), -drop(solve(v, mu)))
  expect_equal(result$p.value, pchisq(4 * drop(t(mu) %*% solve(v) %*% mu), 2, lower.tail = FALSE))
  expect_true(is.na(.laplace_test(scores, c(TRUE, TRUE, FALSE, FALSE, FALSE))$p.value))
  singular <- .laplace_test(cbind(scores[, 1], scores[, 1]), use)
  expect_true(is.na(singular$p.value))
  expect_true(all(is.na(singular$bias)))
})

test_that("failed Laplace draws leave gaps and do not leak into later scores", {
  obj <- RTMB::MakeADFun(function(p) {
    -RTMB::dnorm(p$u, log = TRUE) - RTMB::dnorm(p$observed, p$mu + p$u, log = TRUE)
  }, list(mu = 0, u = 0, observed = 0), random = "u", silent = TRUE)
  k <- 0L
  sim <- function() {
    k <<- k + 1L
    if (k == 1L) stop("simulation failed")
    if (k == 2L) return(list(observed = 1))
    list(u = 0, observed = if (k == 3L) Inf else 2)
  }
  scores <- .laplace_scores(obj, sim, 4L)
  expect_identical(scores$failures$replicate, 1:3)
  expect_match(scores$failures$reason[1], "simulation failed")
  expect_equal(unname(scores$joint[, 1]), c(NA, NA, NA, -2))
  expect_equal(unname(scores$marginal[, 1]), c(NA, NA, NA, -1))
})

test_that("unsupported Laplace fits and invalid inputs have explicit explanations", {
  fit <- evaluation_fit
  expect_error(check_laplace(), "No models")
  expect_error(check_laplace(fit, model_list = list(A = fit)), "not both")
  expect_error(check_laplace(structure(list(), class = "tam_ref")), "tam_fit")
  for (bad in list("1", -1, NA, 2.5, Inf, c(1, 2))) {
    expect_error(check_laplace(fit, n = bad), "integer")
    expect_error(check_laplace(fit, seed = bad), "seed")
  }
  expect_match(check_laplace(fit, n = length(fit$opt$par))$notes, "fixed parameters")
  expect_match(check_laplace(N_dev)$notes, "projections")
  fit$dat$obs_map$family <- "gamma"
  expect_match(check_laplace(fit)$notes, "lognormal")
  fit$dat$obs_map$family <- "lognormal"
  fit$dat$covariates <- list(temp = list())
  expect_match(check_laplace(fit)$notes, "covariate")
})
