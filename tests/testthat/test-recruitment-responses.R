test_that("stock-recruit controls stay out of data formulas and aliases agree", {
  H <- 50000
  variant <- "saturating"
  prepare <- function(mu, years = 2000:2008) {
    make_test_dat(years = years, ages = 2:6, N_settings = list(process = "off"),
      R_settings = list(process = "iid", mu_form = mu),
      proj_settings = list(n_proj = 2, F_mult = .8))
  }
  for (forms in list(
    list(~ tinyAM::sat_bh(S_total, 2, H), ~ bh(ssb, type = variant, x50 = H)),
    list(~ sat_ricker(ssb), ~ ricker(ssb, type = variant, x50 = NULL)),
    list(~ sig_ricker(ssb, 2, 1.2), ~ ricker(ssb, 2, "sigmoid", 1.2))
  )) {
    a <- prepare(forms[[1]])
    b <- prepare(forms[[2]])
    expect_identical(a$rec$curve, b$rec$curve)
    expect_identical(make_par(a), make_par(b))
    expect_equal(nll_fun(make_par(a), a), nll_fun(make_par(b), b))
  }
  expect_error(prepare(~ sat_bh(ssb), 2000:2005), "saturated")
  expect_no_error(prepare(~ sat_bh(ssb, x50 = H), 2000:2005))
  expect_error(prepare(~ bh(ssb, shape = 2)), "shape")
  expect_error(prepare(~ ricker(ssb, type = "logistic")), "type")
  expect_error(prepare(~ ricker(ssb, type = "sigmoid", x50 = H)), "x50")
  expect_error(prepare(~ sat_bh(ssb, x50 = H, x50 = 1)), "multiple|matched")
  expect_error(prepare(~ sat_bh(ssb) * year), "additive")
  for (bad in list(0, -1, NA_real_, Inf, c(1, 2), "1")) {
    expect_error(prepare(~ sat_ricker(ssb, x50 = bad)), "x50")
  }
})

test_that("stock-recruit transformations operate before both density regulators", {
  p <- list(log_sr_beta = log(.01), log_sr_alpha = log(4),
    log_sr_shape = log(2), sr_effect = 0, log_sr_x50 = log(50))
  for (family in c("bh", "ricker")) {
    curve <- list(type = family, variant = "sigmoid")
    expected <- if (family == "bh") 80 else 100 * exp(-.25)
    expect_equal(exp(.rec_log_input(log(50), p, curve)), 25)
    expect_equal(exp(.rec_log_curve(log(50), p, curve)), expected)
    curve$variant <- "saturating"
    S <- c(.1, 50, 200)
    standard <- if (family == "bh") 4 * S / (1 + .01 * S) else 4 * S * exp(-.01 * S)
    expect_equal(exp(.rec_log_curve(log(S), p, curve)), standard)
    for (b in c(-.8, .8)) {
      q <- p
      q$sr_effect <- b
      X <- S * exp(-b * 50 / (50 + S))
      expected <- if (family == "bh") 4 * X / (1 + .01 * X) else 4 * X * exp(-.01 * X)
      expect_equal(exp(.rec_log_curve(log(S), q, curve)), expected)
      q$log_sr_alpha <- log(.004)
      q$log_sr_beta <- log(.00001)
      q$log_sr_x50 <- log(50000)
      expect_equal(exp(.rec_log_curve(log(1000 * S), q, curve)), expected)
    }
    tape <- RTMB::MakeTape(function(theta) {
      p$log_sr_x50 <- theta[1]
      p$sr_effect <- theta[2]
      .rec_log_curve(log(S), p, curve)
    }, c(log(50), 0))
    expect_equal(tape$jacobian(c(log(50), 0))[, 1], numeric(3))
    expect_equal(.rec_log_input(c(-1000, 1000), list(sr_effect = 1, log_sr_x50 = 0), curve),
      c(-1001, 1000))
  }
})

test_that("midpoint diagnostics and warm starts respect historical inputs and curve identity", {
  prepare <- function(form) make_test_dat(years = 2000:2009, ages = 2:6,
    R_settings = list(process = "iid", mu_form = form),
    proj_settings = list(n_proj = 3, F_mult = .8))
  d <- prepare(~ sat_ricker(ssb, x50 = 3))
  p <- make_par(d)
  p$sr_effect <- -5
  obj <- RTMB::MakeADFun(function(p) nll_fun(p, d), p, silent = TRUE)
  fit <- structure(list(dat = d, obj = obj, parameter_values = obj$par,
    rep = list(rec_log_parent = log(c(1:8, .1, .2, .3)))), class = "tam_fit")
  expect_setequal(.density_advisories(fit)$issue, c("nonmonotone_spawners", "density_midpoint"))
  same <- prepare(~ ricker(ssb, type = "saturating", x50 = 3))
  expect_equal(.start_parameters(fit, same)$sr_effect, -5)
  other <- prepare(~ sat_bh(ssb, x50 = 3))
  expect_false(any(names(.rec_curve_parameters(d$rec$curve)) %in% names(.start_parameters(fit, other))))
  fit$parameter_values["sr_effect"] <- 0
  expect_setequal(.density_advisories(fit)$issue, c("density_contrast", "density_midpoint"))
})
