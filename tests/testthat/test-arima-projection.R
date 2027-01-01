# Condition the joint ARMA(1,1) covariance on the entire historical series.
# For integrated models the series contains annual differences.
arma11_forecast <- function(history, horizon, phi, theta) {
  n <- nrow(history)
  v <- (1 + 2 * phi * theta + theta^2) / (1 - phi^2)
  covariance <- toeplitz(c(v, (phi * v + theta) * phi^(0:(n + horizon - 2L))))
  past <- seq_len(n)
  future <- n + seq_len(horizon)
  weights <- covariance[future, past] %*% solve(covariance[past, past])
  list(mean = weights %*% history,
    variance = covariance[future, future] - weights %*% covariance[past, future])
}

test_that("catch-conditioned N projections preserve ARIMA history and forecast uncertainty", {
  catch <- c(100, 80, 60)
  phi <- .4
  theta <- .8
  for (d in 0:1) {
    dat <- make_test_dat(years = 2000:2005, ages = 2:5,
      N_settings = list(process = "cor_arima", order = c(1, d, 1), sd_form = ~ 0 + factor(age)),
      proj_settings = list(n_proj = length(catch), catch = catch))
    p <- make_par(dat)
    p$log_r0 <- log(1e5)
    p$log_r[] <- p$log_r0
    p$log_n[] <- log(5e4) + seq(-.2, .2, length.out = length(p$log_n))
    p$log_f[] <- log(.15)
    p$log_sd_r <- p$log_sd_f <- log(.025)
    sd <- c(.12, .17, .23)
    rho <- -.35
    p$sd_beta_n[] <- log(sd)
    p$atanh_rho_n[] <- atanh(rho)
    p$raw_ar_n[] <- atanh(phi)
    p$raw_ma_n[] <- -atanh(theta)
    p$eta_n_proj[] <- c(.1, -.07, .04, .13, .17, -.11, -.09, .12, .03)
    future <- which(dat$is_proj)
    obj <- RTMB::MakeADFun(function(par) nll_fun(par, dat), p, silent = TRUE)
    # Conditional errors retain their annual age covariance.
    age_cov <- outer(sd, sd) * toeplitz(rho^(0:2))
    gradient <- as.numeric(obj$gr())[names(obj$par) == "eta_n_proj"]
    expect_equal(gradient, c(p$eta_n_proj %*% solve(age_cov)), tolerance = 1e-9)
    r <- obj$report()
    expect_equal(unname(r$total_yield_pred[future]), catch, tolerance = 1e-8)

    # Reconstruct the deviations from survival, including terminal survivors.
    survivors <- (r$N * exp(-r$Z))[-nrow(r$N), ]
    pred <- survivors[, -ncol(survivors)]
    pred[, ncol(pred)] <- pred[, ncol(pred)] + survivors[, ncol(survivors)]
    eta <- log(r$N[-1L, -1L] / pred)
    series <- if (d) diff(eta) else eta
    rows <- future - 1L - d
    forecast <- arma11_forecast(series[-rows, ], length(catch), phi, theta)
    L <- t(chol(forecast$variance))
    expected <- forecast$mean + L %*% p$eta_n_proj
    expect_equal(unname(series[rows, ]), unname(expected), tolerance = 1e-9)

    # Switching from forecast innovations to absolute states changes the
    # log density by the Jacobian of the conditional prediction error scale.
    absolute <- p
    absolute$log_n <- rbind(p$log_n, log(r$N[future, -1L]))
    absolute$eta_n_proj <- NULL
    expect_equal(nll_fun(absolute, dat) - nll_fun(p, dat),
      ncol(eta) * sum(log(diag(L))), tolerance = 1e-8)

    # Simulation must also recover the scaled innovations for replay.
    simulated <- withr::with_seed(806, nll_fun(p, dat, simulate = TRUE))
    states <- withr::with_seed(806, nll_fun(absolute, dat, simulate = TRUE))
    shared <- intersect(names(p), names(simulated))
    p[shared] <- simulated[shared]
    replay <- obj$report(unlist(p, use.names = FALSE))
    expect_equal(unname(log(replay$N[-1L, -1L])), unname(states$log_n), tolerance = 1e-9)
  }
})

test_that("projected M has the conditional ARMA distribution and leaves historical fits unchanged", {
  prepare <- function(projection = NULL) make_test_dat(years = 2000:2005, ages = 2:5,
    R_settings = list(process = "off", mu_form = ~ 1),
    N_settings = list(process = "off"),
    M_settings = list(process = "arima", order = c(1, 0, 1), first_dev_year = 2002),
    proj_settings = projection)
  dat <- prepare(list(n_proj = 3, F_mult = 1))
  p <- make_par(dat)
  p$raw_ar_m[] <- atanh(-.35)
  p$raw_ma_m[] <- -atanh(.7)
  p$log_sd_m <- log(.15)
  history <- matrix(c(-.2, .1, .3, -.15), 4, 1)
  forecast <- arma11_forecast(history, 3, -.35, .7)
  p$log_m[] <- log(.2) + c(history, forecast$mean)
  obj <- RTMB::MakeADFun(function(par) nll_fun(par, dat), p, silent = TRUE)
  future <- tail(which(names(obj$par) == "log_m"), 3)
  expect_equal(as.numeric(obj$gr())[future], numeric(3), tolerance = 1e-9)
  variance <- solve(obj$he()[future, future])
  expect_equal(unname(variance), .15^2 * forecast$variance, tolerance = 1e-9)

  # Only M has future states here. Integrate their joint Gaussian density.
  integrated <- obj$fn() - .5 * (3 * log(2 * pi) + as.numeric(determinant(variance)$modulus))
  p$log_m <- p$log_m[seq_len(nrow(history)), , drop = FALSE]
  expect_equal(integrated, nll_fun(p, prepare()), tolerance = 1e-10)
})
