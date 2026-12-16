# Base R supplies the marginal variance and autocorrelations for unit innovation SD.
arma_year_covariance <- function(ny, phi, theta) {
  variance <- stats::makeARIMA(phi, theta, numeric())$Pn[1, 1]
  acf <- stats::ARMAacf(phi, theta, lag.max = max(1L, ny - 1L))
  variance * toeplitz(acf[seq_len(ny)])
}

arma_log_density <- function(x, sd, phi, rho, theta) {
  age <- outer(sd, sd) * toeplitz(rho^(seq_len(ncol(x)) - 1L))
  covariance <- kronecker(age, arma_year_covariance(nrow(x), phi, theta))
  L <- t(chol(covariance))
  sum(dnorm(forwardsolve(L, c(x)), log = TRUE)) - sum(log(diag(L)))
}

test_that("short ARIMA histories have the exact joint Gaussian density", {
  x <- matrix(sin(1:21), 7, 3)
  sd <- c(.2, .4, .6)
  for (model in list(
    list(phi = c(1.2, -.5), theta = numeric()),
    list(phi = numeric(), theta = c(-.45, .2, .1)),
    list(phi = c(.4, -.3, .1), theta = c(.35, -.15))
  )) {
    for (n in c(1, 2, 7)) {
      z <- x[seq_len(n), , drop = FALSE]
      expected <- arma_log_density(z, sd, model$phi, -.4, model$theta)
      expect_equal(dprocess(z, sd, model$phi, -.4, model$theta), expected, tolerance = 1e-10)
      # Conditioning on the preceding level leaves the same density for changes.
      path <- apply(rbind(c(3, -2, 1), z), 2, cumsum)
      expect_equal(dprocess(path, sd, model$phi, -.4, model$theta, d = 1),
        expected, tolerance = 1e-10)
    }
  }
})

test_that("the ARIMA tape retains all coefficients when they start at zero", {
  x <- matrix(c(.1, -.3, .8, .4, .5, .2, .1, -.2, .7, .3), 5, 2)
  for (d in 0:1) {
    reference <- function(b) {
      arma_log_density(if (d) diff(x) else x, exp(b[1:2]), b[3:4], b[5], b[6:7])
    }
    obj <- RTMB::MakeADFun(function(p) {
      b <- p$b
      dprocess(x, exp(b[1:2]), b[3:4], b[5], b[6:7], d)
    }, list(b = numeric(7)), silent = TRUE)
    for (b in list(numeric(7), c(log(.4), log(.2), -.3, .2, .4, .2, -.15))) {
      gradient <- apply(diag(7) * 1e-6, 1, function(h) {
        (reference(b + h) - reference(b - h)) / 2e-6
      })
      expect_equal(obj$fn(b), reference(b), tolerance = 1e-10)
      expect_equal(as.numeric(obj$gr(b)), gradient, tolerance = 1e-7)
      expect_true(all(is.finite(obj$he(b))))
    }
  }
})

test_that("simulated ARIMA increments reproduce startup and age covariance", {
  phi <- c(.55, -.3)
  theta <- .4
  sd <- rep(c(.2, .5), 4000)
  path <- withr::with_seed(536, rprocess(6, length(sd), sd, phi, -.3, theta, d = 1))
  expect_equal(path[1, ], numeric(length(sd)))
  changes <- sweep(diff(path), 2, sd, "/")
  target <- arma_year_covariance(5, phi, theta)
  expect_lt(max(abs(cov(t(changes)) - target)), .12)
  expect_lt(max(abs(cov(t(changes[, -1]), t(changes[, -length(sd)])) + .3 * target)), .12)
})

test_that("zero higher lags recover the existing process densities", {
  x <- matrix(c(.1, .3, -.2, .4, .2, .8), 3, 2)
  for (rho in c(0, -.4)) {
    for (phi in c(0, .6, 1)) {
      expect_equal(dprocess(x, .3, c(if (phi == 1) 0 else phi, 0), rho, theta = 0,
        d = as.integer(phi == 1)), dprocess(x, .3, phi, rho), tolerance = 1e-10)
    }
  }
  expect_equal(dprocess(x[1, , drop = FALSE], theta = .3, d = 1), 0)
})

test_that("AR and MA transforms keep polynomial roots outside the unit circle", {
  for (raw in list(c(.9, -.6), c(-.5, .1, .4, -.25))) {
    phi <- .arima_coefficients(raw)
    theta <- .arima_coefficients(raw, ma = TRUE)
    expect_true(all(Mod(polyroot(c(1, -phi))) > 1))
    expect_true(all(Mod(polyroot(c(1, theta))) > 1))
    expect_equal(stats::ARMAacf(phi, lag.max = length(raw), pacf = TRUE),
      tanh(raw), tolerance = 1e-5)
  }
  x <- matrix(0, 3, 1)
  expect_error(dprocess(x, theta = c(.8, -.7)), "theta|invertib")
  expect_error(rprocess(4, phi = 1, theta = .3), "phi|stationar")
  expect_error(dprocess(x, d = 2), "d")
  expect_error(rprocess(4, d = .5), "d")
})

test_that("persistent higher orders retain finite startup variances and gradients", {
  for (q in 0:1) {
    objective <- RTMB::MakeADFun(function(p) {
      spec <- list(phi = .arima_coefficients(p$raw), theta = rep(.3, q),
                   partial = .arima_partial(p$raw), d = 0L)
      -.dprocess_scaled(matrix(sin(1:12)), 1, "arima", arima = spec)
    }, list(raw = rep(5, 4)), silent = TRUE)
    expect_true(is.finite(objective$fn()))
    expect_true(all(is.finite(objective$gr())))
  }
})

test_that("fitting simulated changes recovers signed AR and MA coefficients", {
  # Use an independent generator and independent replicates of short histories.
  x <- withr::with_seed(387, replicate(100,
    as.numeric(stats::arima.sim(list(ar = .6, ma = .4), n = 35, sd = .3))))
  levels <- rbind(0, apply(x, 2, cumsum))
  obj <- RTMB::MakeADFun(function(p) {
    -dprocess(levels, sd = exp(p$s), phi = tanh(p$ar), theta = tanh(p$ma), d = 1L)
  }, list(s = log(.5), ar = atanh(.5), ma = 0), silent = TRUE)
  fit <- nlminb(obj$par, obj$fn, obj$gr)
  expect_equal(fit$convergence, 0)
  est <- unname(c(exp(fit$par[1]), tanh(fit$par[2:3])))
  expect_lt(max(abs(est - c(.3, .6, .4))), .08)
})
