test_that("Beverton-Holt shape defaults preserve the original model and count only free parameters", {
  prepare <- function(form, years = 2000:2008) {
    make_test_dat(years = years, ages = 2:8, N_settings = list(process = "off"),
      R_settings = list(process = "iid", mu_form = form))
  }
  ordinary <- prepare(~ bh(ssb))
  fixed <- prepare(~ bh(ssb, type = "sigmoid", shape = 1))
  free <- prepare(~ bh(ssb, type = "sigmoid", shape = NULL))
  wrapper <- prepare(~ tinyAM::sig_bh(S_total))
  p <- make_par(ordinary)
  expect_false("log_sr_shape" %in% names(p))
  expect_identical(make_par(fixed), p)
  expect_identical(nll_fun(p, fixed), nll_fun(p, ordinary))
  expect_identical(prepare(~ sig_bh(ssb, shape = c(k = 1L)))$rec$curve, fixed$rec$curve)
  expect_identical(free$rec$curve, wrapper$rec$curve)
  q <- make_par(free)
  expect_identical(make_par(wrapper), q)
  expect_identical(setdiff(names(q), names(p)), "log_sr_shape")
  expect_equal(q$log_sr_shape, 0)
  expect_equal(nll_fun(q, free), nll_fun(p, ordinary), tolerance = 1e-12)
  q$log_sr_shape <- log(.75)
  expect_equal(nll_fun(q, wrapper), nll_fun(p, prepare(~ sig_bh(ssb, shape = .75))))

  # Three eligible years allow two curve coefficients plus estimation of the IID SD.
  expect_no_error(prepare(~ sig_bh(ssb, shape = 2), 2000:2004))
  expect_error(prepare(~ sig_bh(ssb), 2000:2004), "saturated")
  for (bad in list(0, -.5, NA_real_, Inf, c(1, 2), "2")) {
    expect_error(prepare(~ sig_bh(ssb, shape = bad)), "shape")
  }
  expect_error(prepare(~ ricker(ssb, shape = 2)), "ricker|shape")
  expect_error(prepare(~ sig_bh(ssb) + bh(ssb)), "one stock-recruit")
  expect_error(prepare(~ sig_bh(ssb) * year), "additive")
  expect_error(make_test_dat(index_settings = list(q_form = ~ sig_bh(ssb))), "restricted")
  expect_error(make_test_dat(R_settings = list(process = "rw", mu_form = ~ sig_bh(ssb))), "RW")
})

test_that("shape preserves half-saturation and plateau across biomass units", {
  p <- list(log_sr_alpha = log(4), log_sr_beta = log(.02))
  S <- c(.01, 10, 50, 250, 1e5)
  scaled <- lapply(p, function(x) x - log(1000))
  for (shape in c(.6, 1, 2.5)) {
    expected <- 200 / (1 + (50 / S)^shape)
    curve <- list(type = "bh", variant = "sigmoid", shape = shape)
    expect_equal(exp(.rec_log_curve(log(S), p, curve)), expected)
    expect_equal(exp(.rec_log_curve(log(1000 * S), scaled, curve)), expected)
  }
  # The direct powers underflow or overflow at these densities.
  curve$shape <- 4
  obj <- RTMB::MakeADFun(function(x) sum(.rec_log_curve(x$log_S, p, curve)),
    list(log_S = log(50) + c(-400, 400)), silent = TRUE)
  expect_equal(as.numeric(obj$fn(obj$par)), 2 * log(200) - 1600)
  expect_equal(as.numeric(obj$gr(obj$par)), c(4, 0), tolerance = 1e-10)
})

test_that("sigmoidal recruitment uses lagged spawning biomass in simulation and projections", {
  obs <- cod_obs
  obs$maturity$spawn_time <- .25
  for (spec in list(
    list(process = "off", mu_form = ~ sig_bh(ssb, lag = 3, shape = 2)),
    list(process = "ar1", mu_form = ~ sig_bh(ssb, lag = 3), phi = .4, sd = .2)
  )) {
    dat <- make_test_dat(data = obs, years = 2000:2008, ages = 2:8,
      N_settings = list(process = "off"), F_settings = list(process = "off", mu_form = ~ 1),
      R_settings = spec, proj_settings = list(n_proj = 4, F_mult = .5))
    p <- make_par(dat)
    expect_identical(dat$rec$boundary, 1:3)
    if (spec$process == "ar1") p$log_sr_shape <- log(2)
    else expect_false("log_sr_shape" %in% names(p))
    sim <- withr::with_seed(731, nll_fun(p, dat, simulate = TRUE))
    if (spec$process == "ar1") p$log_r <- sim$log_r
    obj <- RTMB::MakeADFun(function(p) nll_fun(p, dat), p, silent = TRUE)
    expect_true(all(is.finite(obj$gr(obj$par))))
    r <- obj$report()
    # The final projected cohort has a projected parent year.
    S <- rowSums(r$N * r$W * r$P * exp(-.25 * r$Z))[dat$rec$eligible - 3L]
    expect_equal(unname(exp(r$rec_log_parent)), unname(S))
    expect_equal(unname(r$rec_log_mean[1]), p$log_r0)
    expected <- exp(p$log_sr_alpha - p$log_sr_beta) / (1 + (exp(-p$log_sr_beta) / S)^2)
    expect_equal(unname(exp(r$rec_log_mean)), unname(expected))
    deviations <- sim$log_r - log(expected)
    if (spec$process == "ar1") {
      shocks <- deviations - .4 * c(0, head(deviations, -1))
      shocks[1] <- shocks[1] * sqrt(1 - .4^2)
      expect_equal(unname(shocks), withr::with_seed(731, rnorm(length(S), sd = .2)))
    } else {
      expect_equal(unname(deviations), numeric(length(S)), tolerance = 1e-10)
    }
  }
})

test_that("curve intervals include shape, covariate and cross-parameter uncertainty", {
  obs <- cod_obs
  obs$pop_covariates$temp <- (obs$pop_covariates$year - 2000) / 4
  for (form in list(~ sig_bh(ssb) + temp, ~ bh(ssb, type = "sigmoid", shape = 1.6) + temp,
                    ~ sig_ricker(ssb) + temp, ~ sat_bh(ssb) + temp,
                    ~ sat_ricker(ssb, x50 = 50000) + temp, ~ sat_ricker(ssb) + temp)) {
    dat <- make_test_dat(data = obs, years = 2000:2008, ages = 2:8,
      N_settings = list(process = "off"), R_settings = list(process = "iid", mu_form = form))
    p <- make_par(dat)
    p$rec_beta[] <- .2
    if (!is.null(p$log_sr_shape) && dat$rec$curve$type == "bh") p$log_sr_shape <- log(1.6)
    obj <- RTMB::MakeADFun(function(p) nll_fun(p, dat), p, silent = TRUE)
    # Supply a known, non-diagonal covariance and check against numerical derivatives.
    n <- length(obj$par)
    V <- diag(.01, n) + .002
    sdr <- RTMB::sdreport(obj, par.fixed = obj$par, hessian.fixed = solve(V),
      getReportCovariance = FALSE)
    fit <- structure(list(dat = dat, obj = obj, rep = obj$report(), sdrep = sdr), class = "tam_fit")
    recruitment <- tidy_recruitment(fit)
    curve <- recruitment$curve
    expect_identical(unique(curve$parent_unit), "tonnes")
    expect_identical(unique(recruitment$pairs$parent_unit), "tonnes")
    value <- function(x) {
      beta <- exp(x[["log_sr_beta"]])
      S <- curve$ssb
      if ("sr_effect" %in% names(x)) {
        H <- if ("log_sr_x50" %in% names(x)) exp(x[["log_sr_x50"]]) else 50000
        S <- S * exp(-x[["sr_effect"]] * H / (S + H))
      } else {
        shape <- if ("log_sr_shape" %in% names(x)) exp(x[["log_sr_shape"]]) else 1.6
        S <- (beta * S)^shape / beta
      }
      cost <- if (dat$rec$curve$type == "bh") log1p(beta * S) else beta * S
      x[["log_sr_alpha"]] + log(S) + x[["rec_beta"]] - cost
    }
    grad <- vapply(seq_len(n), function(i) {
      h <- numeric(n)
      h[i] <- 1e-5
      (value(obj$par + h) - value(obj$par - h)) / 2e-5
    }, numeric(nrow(curve)))
    expect_equal(log(curve$est), value(obj$par))
    expect_equal(curve$productivity, curve$est / curve$ssb)
    expect_equal(curve$productivity_lwr, curve$lwr / curve$ssb)
    expect_true(any(curve$extrapolated) && any(!curve$extrapolated))
    expect_true(all(recruitment$pairs$effective_ssb > 0))
    expect_equal(curve$se, sqrt(diag(grad %*% V %*% t(grad))), tolerance = 1e-7)
    invalid <- fit
    invalid$rep$rec_log_parent[1L] <- NaN
    diagnostic <- tidy_recruitment(invalid)
    expect_null(diagnostic$curve)
    expect_identical(diagnostic$controls, recruitment$controls)
    expect_identical(diagnostic$pairs$parent_unit, recruitment$pairs$parent_unit)
    pars <- tidy_par(fit)$fixed
    row <- subset(pars, par == "sr_shape")
    if (is.null(p$log_sr_shape)) {
      expect_equal(nrow(row), 0L)
    } else {
      expect_equal(row$est, exp(p$log_sr_shape))
      expect_identical(row$unit, "unitless")
      expect_true("sr_shape" %in% .fixed_parameter_groups(pars)$Recruitment$par)
    }
  }
})

test_that("shape support checks exclude projected parent pairs", {
  d <- make_test_dat(years = 2000:2009, ages = 2:8,
    R_settings = list(process = "iid", mu_form = ~ sig_bh(ssb)),
    proj_settings = list(n_proj = 3, F_mult = 1))
  fit <- list(dat = d, rep = list(rec_log_parent = log(c(1:8, .1, .2, .3))),
    sdrep = list(pdHess = TRUE, par.fixed = c(log_sr_beta = -log(2.5), log_sr_shape = 0),
      cov.fixed = diag(c(.01, 1))))
  issues <- .rec_fit_advisories(fit)
  expect_true("stock_recruit_low_biomass" %in% issues$issue)
  expect_match(issues$detail[issues$issue == "stock_recruit_uncertainty"], "sr_shape")
  fit$sdrep$par.fixed[1] <- -log(3.5)
  expect_false("stock_recruit_low_biomass" %in% .rec_fit_advisories(fit)$issue)
})
