test_that("mortality contrasts use historical support and propagate midpoint covariance", {
  d <- make_test_dat(years = 2000:2007, ages = 2:6,
    N_settings = list(process = "off"), F_settings = list(process = "off", mu_form = ~ 1),
    M_settings = list(process = "off", mu_supplied = ~ I(.2),
      mu_form = ~ 0 + density_dependent(N, type = "saturating", x50 = 5.5) +
        density_dependent(biomass, type = "saturating")),
    proj_settings = list(n_proj = 2, F_mult = 1))
  p <- make_par(d)
  p$beta_cov[] <- c(.8, -.06)
  p$log_M_x50[] <- log(35)
  obj <- RTMB::MakeADFun(function(p) nll_fun(p, d), p, silent = TRUE)
  V <- diag(.01, length(obj$par)) + .003
  sdr <- RTMB::sdreport(obj, par.fixed = obj$par, hessian.fixed = solve(V),
    getReportCovariance = FALSE)
  # Deliberately extreme first and projected years must not extend historical support.
  N <- outer(c(300, 1:7, 100, 110), seq(-.2, .2, .1), "+")
  fit <- list(dat = d, sdrep = sdr, rep = list(N = N, W = N * 0 + 2))
  out <- .mortality_density_tables(fit, .95)
  for (free in c(FALSE, TRUE)) {
    rows <- subset(out$mortality_density, x50_estimated == free)
    curve <- subset(out$mortality_response, x50_estimated == free)
    x <- if (free) rowSums(2 * N[-1, ]) else as.vector(N[-1, ])
    b <- if (free) -.06 else .8
    H <- if (free) 35 else 5.5
    expect_equal(rows$year, rep(2001:2009, length.out = length(x)))
    expect_equal(rows$age, if (free) rep(NA_integer_, 9) else rep(2:6, each = 9))
    expect_equal(rows$is_proj, rows$year > 2007)
    expect_equal(rows$input, x)
    expect_equal(rows$log_effect, b * x / (H + x))
    expect_equal(rows$multiplier, exp(rows$log_effect))
    expect_equal(unique(curve$unit), if (free) "tonnes" else "thousand fish")
    expect_equal(unique(curve$x50), H)
    limits <- range(x[!rows$is_proj])
    expect_equal(range(curve$input), c(.8, 1.2) * limits)
    expect_equal(curve$extrapolated, curve$input < limits[1] | curve$input > limits[2])
    f <- curve$input / (H + curve$input)
    dh <- if (free) -b * H * curve$input / (H + curve$input)^2 else 0
    se <- sqrt(.013 * (f^2 + dh^2) + 2 * .003 * f * dh)
    expect_equal(unique(curve$se_scale), "log")
    expect_equal(curve$se, se)
    expect_equal(curve$est, exp(b * f))
    expect_equal(curve$lwr, exp(b * f - qnorm(.975) * se))
    expect_equal(curve$upr, exp(b * f + qnorm(.975) * se))
  }
  # Only two historical years above the N midpoint, despite five ages per year.
  issues <- .density_advisories(fit)
  expect_setequal(issues$issue, c("density_midpoint", "density_contrast"))
})
