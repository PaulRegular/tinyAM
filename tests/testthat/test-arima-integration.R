test_that("ARIMA orders reproduce the existing population likelihoods at matched parameters", {
  for (type in c("iid", "ar1", "rw", "cor_iid", "cor_ar1", "cor_rw")) {
    plain <- .process_type(type)
    order <- switch(plain, iid = c(0, 0, 0), ar1 = c(1, 0, 0), rw = c(0, 1, 0))
    mean <- if (plain != "rw") ~ 1
    prepare <- function(process, recruitment, order = NULL) {
      spec <- list(process = process, order = order)
      make_test_dat(years = 2000:2009, ages = 2:6, N_settings = spec,
        R_settings = list(process = recruitment, order = order, mu_form = mean),
        M_settings = c(spec, list(age_breaks = c(3, 5, 7))),
        F_settings = c(spec, list(mu_form = mean)))
    }
    original <- prepare(type, plain)
    alternative <- prepare(if (.process_cor(type)) "cor_arima" else "arima", "arima", order)
    p <- make_par(original)
    for (nm in c("log_r", "log_n", "log_m", "log_f")) {
      p[[nm]][] <- sin(seq_along(p[[nm]])) / 2
    }
    a <- .merge_start_par(make_par(alternative), p)
    for (nm in grep("^raw_ar_", names(a), value = TRUE)) a[[nm]][] <- atanh(.5)
    if (type %in% c("cor_ar1", "cor_iid")) {
      for (nm in grep("^atanh_rho_", names(a), value = TRUE)) a[[nm]][] <- atanh(.5)
    }
    expect_equal(unname(nll_fun(a, alternative)), unname(nll_fun(p, original)), tolerance = 1e-10)
    # The same random numbers propagate through the whole population.
    sim <- withr::with_seed(136, nll_fun(a, alternative, simulate = TRUE))
    baseline <- withr::with_seed(136, nll_fun(p, original, simulate = TRUE))
    for (nm in c("log_r", "log_n", "log_m", "log_f", "log_obs")) {
      expect_equal(sim[[nm]], baseline[[nm]], tolerance = 1e-9)
    }
  }
})

test_that("recruitment conditions on the correct anchor, trend and pre-parent years", {
  for (d in 0:1) {
    dat <- make_test_dat(years = 2000:2012, ages = 2:7,
      N_settings = list(process = "off"),
      F_settings = list(process = "off", mu_form = ~ 1),
      R_settings = list(process = "arima", order = c(1, d, 1), sd = .3,
        mu_form = if (d) ~ I(year - 2000) else ~ bh(ssb, lag = 3)),
      proj_settings = list(n_proj = 3, F_mult = 1))
    par <- make_par(dat)
    par$log_r0 <- 1
    if (d) par$rec_beta[] <- .12
    par$raw_ar_r[] <- atanh(.4)
    par$raw_ma_r[] <- -atanh(-.2)
    pop <- withr::with_seed(425, .population_states(par, dat, dat$W * 0 + .4, simulate = TRUE))
    rows <- dat$rec$eligible
    expect_equal(rows[1], if (d) 2L else 4L)
    u <- unname(pop$log_R - pop$log_mu_R)
    x <- if (d) diff(u) else u[rows]
    n <- length(x)
    covariance <- .3^2 * toeplitz(stats::ARMAacf(.4, -.2, lag.max = n - 1L)) *
      stats::makeARIMA(.4, -.2, numeric())$Pn[1, 1]
    errors <- withr::with_seed(425, rnorm(n))
    L <- t(chol(covariance))
    expect_equal(x, drop(L %*% errors), tolerance = 1e-9)
    expect_equal(unname(pop$eta_R[rows]), diag(L) * errors, tolerance = 1e-9)
    expect_equal(.rec_nll(pop$log_R, pop$log_mu_R, par, dat),
      sum(log(diag(L)) - dnorm(errors, log = TRUE)), tolerance = 1e-9)
  }
})

test_that("each fleet uses its own time coefficients and retains its terminal shape", {
  dat <- prepare_tam(sim_cod_obs, years = 1:9, ages = 2:6,
    F_settings = list(process = "cor_arima", order = c(1, 0, 1), mu_form = ~ fleet,
      cor_form = list(age = ~ 1, year = ~ fleet),
      age_breaks = list(Gillnet = NULL, Longline = NULL, Trawl = c(2, 7))),
    proj_settings = list(n_proj = 2, F_mult = list(Gillnet = .5, Longline = 1, Trawl = 2)),
    index_settings = list(q_form = ~ survey))
  par <- make_par(dat)
  par$log_f[] <- sin(seq_along(par$log_f))
  par$raw_ar_f[] <- atanh(c(.1, -.3, .6))
  par$raw_ma_f[] <- -atanh(c(-.5, .1, .2))
  par$atanh_rho_f[] <- atanh(-.3)
  obj <- RTMB::MakeADFun(function(p) nll_fun(p, dat), par, silent = TRUE)
  expect_true(all(is.finite(obj$gr())))
  fit <- obj$report()
  expect_equal(unname(fit$arima_coef), c(.1, -.3, .6, -.5, .1, .2))
  expected <- 0
  for (i in seq_along(dat$fleets)) {
    cols <- dat$F_states$fleet == dat$fleets[i]
    expected <- expected + dprocess(par$log_f[, cols, drop = FALSE], rho = -.3,
      phi = c(.1, -.3, .6)[i], theta = c(-.5, .1, .2)[i])
    fleet <- fit$F_fleet[, , dat$fleets[i]]
    expect_equal(unname(fleet[11, ]), unname(fleet[9, ]) * dat$proj_settings$F_mult[2, i])
  }
  expect_equal(.fleet_F_process(par$log_f, log(.F_matrix(fit$mu_F_fleet, dat)), par, dat), expected)
})

test_that("ARIMA fits report coefficients, scaled innovations and joint samples", {
  fit <- fit_tam(cod_obs, years = 1983:2015, ages = 2:8, silent = TRUE,
    N_settings = list(process = "off"),
    F_settings = list(process = "off", mu_form = ~ factor(age) + factor(year)),
    R_settings = list(process = "arima", mu_form = ~ 1, order = c(2, 0, 0)),
    index_settings = list(q_form = ~ q_block))
  expect_true(check_tam(fit)$is_converged)
  b <- subset(tidy_par(fit)$fixed, par == "phi_r")
  expect_equal(b$coef, c("year lag 1", "year lag 2"))
  expect_true(all(is.finite(b$se) & b$se > 0))
  expect_equal(b$est, unname(fit$rep$arima_coef))
  expect_false("arima_coef" %in% names(tidy_pop(fit)))
  residuals <- process_residuals(fit, process_seed = 129)
  expect_equal(residuals, process_residuals(fit, process_seed = 129))
  sd <- fit$fixed_par$est[fit$fixed_par$par == "sd_r"]
  expect_equal(residuals$recruitment$fitted[-(1:2)], fit$rec$innovation$est[-(1:2)] / sd,
    tolerance = 1e-6)
  expect_true(is.finite(as.numeric(AIC(fit))))
})

test_that("ARIMA advisories identify roots near a boundary and cancelling terms", {
  fit <- list(dat = list(R_settings = list(process = "arima", order = c(1, 0, 1)),
    N_settings = list(process = "off"), F_settings = list(process = "off"),
    M_settings = list(process = "off")), rep = list(arima_coef = c(.99, -.99)),
    fixed_par = data.frame(par = c("phi_r", "theta_r"), coef = "year lag 1",
      est = c(.99, -.99), se = c(.1, .8)))
  expect_setequal(.arima_advisories(fit)$issue,
    c("arima_boundary", "arima_cancellation", "arima_uncertainty"))
})
