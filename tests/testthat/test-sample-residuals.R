test_that("one retained state determines all catch and survey residuals", {
  fit <- evaluation_fit
  par <- fit$parameter_values
  random <- fit$obj$env$lrandom()
  states <- array(0, c(3, 2, sum(random)), dimnames = list(NULL, NULL, .state_labels(fit)))
  for (i in 1:3) for (j in 1:2) {
    states[i, j, ] <- par[random] + .03 * sin(seq_len(sum(random)) * i + j)
  }
  draws <- structure(list(method = "mle-mvn", fixed = fit$opt$par,
    source = .sample_source(fit), states = states, seed = 123456L), class = "tam_samples")
  withr::local_seed(813)
  before <- .Random.seed
  result <- residuals(fit, draws = draws, residual_seed = 13)
  info <- attr(result, "quantile")
  expect_identical(info$method, draws$method)
  expect_identical(info$seed, 13L)
  expect_identical(result, residuals(fit, draws = draws, method = "mle-mvn",
    residual_seed = 13, iteration = info$iteration, chain = info$chain))
  expect_identical(result, residuals(fit, draws = draws, residual_seed = 13, iteration = info$iteration))
  expect_identical(.Random.seed, before)
  expect_identical(par, fit$parameter_values)
  par[random] <- states[info$iteration, info$chain, ]
  reference <- fit$obj$report(par)
  included <- fit$dat$obs_map$is_observed
  expect_identical(is.finite(result$residual), included)
  expect_equal(result$quantile_pred, unname(exp(reference$log_pred)))
  expect_equal(result$quantile_sd, unname(reference$sd_obs))
  expect_equal(result$residual[included],
    unname(((log(result$obs) - reference$log_pred) / reference$sd_obs)[included]))
  expect_false(identical(result$residual, residuals(fit, draws = draws,
    chain = 3L - info$chain, iteration = info$iteration)$residual))

  expect_error(residuals(fit, method = "mle-mcmc"), "draws")
  expect_error(residuals(fit, chain = 1L), "draws")
  expect_error(residuals(fit, draws = draws, method = "mle-mcmc"), "match")
  expect_error(residuals(fit, draws = draws, type = "osa"), "quantile")
  expect_error(residuals(fit, draws = draws, iteration = 0), "iteration")
  expect_error(residuals(fit, draws = draws, chain = 1.5), "chain")
  expect_error(residuals(fit, draws = draws, chain = 3), "chain")
  wrong <- draws
  wrong$source$obs[1] <- -1
  expect_error(residuals(fit, draws = wrong), "same fitted model")
  dimnames(draws$states)[[3]] <- rev(.state_labels(fit))
  expect_error(residuals(fit, draws = draws), "order")
})

test_that("state quantiles use the correct zero masses and leave structural gaps", {
  skip_if_not_installed("tweedie", "3.2.0")
  grid <- expand.grid(year = 1:4, age = 2:4)
  data <- make_tam_data(
    catch = transform(grid, obs = c(rep(0, 4), 1, 0, 2, 3, 4, NA, 3, 1), unit = "fish"),
    index = transform(grid, obs = c(0, 1, 2, 3, 4, 0, 2, 1, 3, 2, NA, 1),
      survey = "RV", samp_time = .5, unit = "fish per tow"),
    weight = transform(grid, obs = age, unit = "kg"),
    maturity = transform(grid, obs = as.numeric(age >= 3)))
  dat <- prepare_tam(data,
    N_settings = list(process = "off", init = "exp"),
    R_settings = list(process = "iid", mu_form = ~1),
    F_settings = list(process = "off", mu_form = ~1, age_breaks = 3:5),
    M_settings = list(process = "off", mu_supplied = ~I(.3)),
    catch_settings = list(family = tweedie(1.5), sd_form = ~0, sd_supplied = ~I(1)),
    index_settings = list(q_form = ~1, family = delta_lognormal(y50 = 2)))
  obj <- RTMB::MakeADFun(function(p) nll_fun(p, dat), make_par(dat), random = "log_r", silent = TRUE)
  fit <- list(dat = dat, obj = obj, parameter_values = obj$env$par)
  state <- rep(log(10), sum(obj$env$lrandom()))
  d <- .state_observation_quantiles(fit, state, seed = 11L)
  r <- c(d$catch$quantile_res, d$index$quantile_res)
  expect_identical(is.finite(r), dat$obs_map$is_observed)
  expect_true(all(is.na(r[dat$obs_map$is_structural])))
  zero <- which(dat$obs_map$is_observed & dat$obs_values == 0)
  p_zero <- c(d$catch$p_zero, d$index$p_zero)[zero]
  expect_equal(r[zero], qnorm(p_zero * withr::with_seed(11L, runif(length(zero)))))
})

test_that("residual plots use the selected state and rank Q-Q positions per model", {
  d <- data.frame(model = factor(rep(c("Gaussian", "Stan"), each = 4)),
    year = 2001:2004, obs = 1, pred = 100, sd = .5, family = "lognormal",
    quantile_method = rep(c("mle-mvn", "mle-mcmc"), each = 4),
    quantile_res = c(1, -1, 2, NA, -.5, .2, -.7, 1),
    quantile_pred = 1:8, quantile_sd = .3, quantile_iteration = 3L, quantile_chain = 1L)
  selected <- .observation_residual_data(d, "auto")
  expect_equal(selected$data$pred, d$quantile_pred)
  expect_equal(selected$data$sd, d$quantile_sd)
  expect_identical(selected$status$residual_type, rep("quantile", 2))
  expect_match(selected$data$.residual_source[5], "mle-mcmc.*chain 1.*iteration 3")
  expect_equal(.observation_residual_data(d, "standardized")$data$pred, d$pred)
  p <- plot_resid(d, x = ~log(pred), frame = ~model)
  cells <- p$jsHooks$render[[1L]]$data$views[[3L]]$cells
  expect_equal(as.numeric(cells[[2L]]$data[[1L]]$x), log(5:8))
  p <- plot_resid(d, qq = TRUE, frame = ~model)
  cells <- p$jsHooks$render[[1L]]$data$views[[3L]]$cells
  for (i in 1:2) {
    tr <- cells[[i]]$data[[1L]]
    expect_equal(as.numeric(tr$x)[order(tr$y)], qnorm(ppoints(i + 2L)))
    expect_identical(cells[[i]]$layout$xaxis$range, cells[[i]]$layout$yaxis$range)
    expect_length(cells[[i]]$layout$shapes, 1L)
  }
  expect_error(plot_resid(d, qq = 2), "qq")
})
