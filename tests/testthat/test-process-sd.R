test_that("process SD formulas align to ages and unique M states", {
  obs <- cod_obs
  obs$pop_covariates$age_group <- factor(ifelse(obs$pop_covariates$age < 5, "young", "old"), levels = c("young", "old"))
  dat <- make_test_dat(
    data = obs, years = 1983:1988, ages = 2:6,
    N_settings = list(process = "iid", sd_form = ~age_group),
    F_settings = list(process = "cor_rw", sd_form = ~ factor(age)),
    M_settings = list(process = "iid", mu_supplied = ~ I(.3), age_breaks = c(3, 5, 6), sd_form = ~age_group)
  )
  expect_equal(rownames(dat$process_sd$N$matrix), as.character(3:6))
  expect_equal(rownames(dat$process_sd$F$matrix), as.character(2:6))
  expect_equal(nrow(dat$process_sd$M$matrix), length(dat$M_settings$age_block_start))
  par <- make_par(dat)
  expect_false(any(c("log_sd_n", "log_sd_f", "log_sd_m") %in% names(par)))
  par$sd_beta_n <- c(log(.2), log(2))
  expect_equal(unname(tinyAM:::.process_sd(par, dat, "N")), c(.2, .2, .4, .4))
  expect_true(is.finite(nll_fun(par, dat)))
  set.seed(928)
  expect_true(all(is.finite(nll_fun(par, dat, simulate = TRUE)$log_f)))
})

test_that("M SD support counts only historical states or increments after a delayed start", {
  support <- function(process, last, projections = 0L) {
    dat <- make_test_dat(years = 2000:last, ages = 2:6,
      M_settings = list(process = process, first_dev_year = 2002,
        age_breaks = c(2, 4, 7), sd_form = ~ 0 + I(age > 3)),
      proj_settings = if (projections) list(n_proj = projections, F_mult = 1))
    .process_sd_advisories(dat)$issue
  }
  # Five historical states support five IID contributions but only four increments.
  for (n in c(0L, 3L)) {
    expect_identical(support("iid", 2005, n), "process_SD_support")
    expect_length(support("iid", 2006, n), 0L)
    expect_identical(support("rw", 2006, n), "process_SD_support")
    expect_identical(support("cor_rw", 2006, n), "process_SD_support")
    expect_length(support("cor_ar1", 2006, n), 0L)
  }
})

test_that("all six process densities and gradients match direct Gaussian calculations", {
  x <- matrix(c(.1, .3, -.2, .4, .2, .8), 3, 2)
  sd <- c(.2, .7)
  for (process in c("iid", "rw", "ar1", "cor_iid", "cor_rw", "cor_ar1")) {
    # Construct the full covariance independently, including stationary starts.
    reference <- function(theta) {
      scales <- exp(theta[1:2])
      phi <- if (process %in% c("ar1", "cor_ar1")) theta[3] else 0
      rho <- if (process %in% c("cor_iid", "cor_rw", "cor_ar1")) theta[4] else 0
      z <- if (process %in% c("rw", "cor_rw")) diff(x) else x
      covariance <- kronecker(
        outer(scales, scales) * toeplitz(rho^(0:1)),
        toeplitz(phi^(seq_len(nrow(z)) - 1L))
      ) / (1 - phi^2)
      -.5 * (length(z) * log(2 * pi) + as.numeric(determinant(covariance)$modulus) +
        sum(z * solve(covariance, c(z))))
    }
    theta <- c(log(sd), .5, .3)
    obj <- RTMB::MakeADFun(function(p) {
      phi <- switch(.process_type(process), iid = 0, rw = 1, ar1 = p$theta[3])
      rho <- if (.process_cor(process)) p$theta[4] else 0
      dprocess(x, exp(p$theta[1:2]), phi, rho)
    }, list(theta = theta), silent = TRUE)
    steps <- diag(4L) * 1e-6
    gradient <- apply(steps, 1L, function(h) (reference(theta + h) - reference(theta - h)) / 2e-6)
    expect_equal(obj$fn(), reference(theta), tolerance = 1e-10)
    expect_equal(obj$fn(), .dprocess_scaled(x, sd, process, .5, .3))
    expect_equal(as.numeric(obj$gr()), gradient, tolerance = 1e-7)
    expect_true(all(is.finite(obj$he())))
    # A common SD and a constant age profile represent the same model.
    expect_equal(.dprocess_scaled(x, rep(.4, 2), process, .5, .3),
      .dprocess_scaled(x, .4, process, .5, .3))
  }
})

test_that("RTMB keeps estimated coefficients active when both start at zero", {
  x <- matrix(c(.1, .3, -.2, .4, .2, .8), 3, 2)
  sd <- c(.2, .7)
  obj <- RTMB::MakeADFun(function(p) dprocess(x, sd, p$phi, p$rho),
    list(phi = 0, rho = 0), silent = TRUE)
  expect_equal(obj$fn(), sum(dnorm(x, sd = rep(sd, each = 3), log = TRUE)))
  expect_true(all(abs(obj$gr()) > 1e-6))
  for (phi in c(-.6, 0)) for (rho in c(0, -.4)) {
    expect_equal(obj$fn(c(phi, rho)), dprocess(x, sd, phi, rho))
  }
})

test_that("only a unit coefficient conditions on the first row", {
  x <- matrix(c(.1, -.2), 1, 2)
  sd <- c(.2, .7)
  phi <- 1 - 1e-6
  expect_equal(dprocess(x, sd, phi, .4), dprocess(x, sd / sqrt(1 - phi^2), rho = .4))
  expect_equal(dprocess(x, sd, 1L, .4), 0)
  expect_equal(dprocess(x[, 1, drop = FALSE], .2, .6, .4),
    dprocess(x[, 1, drop = FALSE], .2, .6))
})

test_that("density and simulation reject invalid SDs, correlations and dimensions", {
  x <- matrix(0, 3, 2)
  expect_error(dprocess(x, phi = c(.2, .6)), "phi")
  expect_error(rprocess(3, 2, phi = 1.01), "phi")
  expect_error(dprocess(x, phi = -1), "phi")
  expect_error(dprocess(x, rho = -1), "rho")
  expect_error(rprocess(3, 2, rho = 1), "rho")
  expect_error(rprocess(3, 2, c(.3, 0), phi = 1), "sd")
  expect_error(dprocess(x, rep(.2, 3), phi = 1), "sd")
  expect_error(rprocess(0, 2), "ny")
  expect_error(rprocess(2, 1.5), "na")
  expect_error(dprocess(1:3), "matrix")
})

test_that("process SD guards reject unsupported or conflicting designs", {
  for (form in list(~ rw(age), ~ iid(age), ~year, ~0, ~ age + I(2 * age))) {
    expect_error(make_test_dat(F_settings = list(process = "rw", sd_form = form)), "sd_form")
  }
  expect_error(make_test_dat(M_settings = list(
    process = "iid", mu_supplied = ~ I(.3),
    sd_form = ~ factor(age), age_breaks = c(3, 14)
  )), "within an M age block")
  obs <- cod_obs
  obs$catch$varying <- obs$catch$year
  expect_error(make_test_dat(data = obs, F_settings = list(process = "rw", sd_form = ~varying)), "varies across years")
  obs$catch$varying[] <- NA
  expect_error(make_test_dat(data = obs, F_settings = list(process = "rw", sd_form = ~varying)), "complete covariates")
  expect_error(make_test_dat(N_settings = list(process = "off", sd_form = ~age)), "no process")
})

test_that("default SD formulas retain parameter layouts and simulation draws", {
  dat <- make_test_dat()
  explicit <- make_test_dat(N_settings = list(process = "iid", sd_form = ~1), F_settings = list(process = "rw", sd_form = ~1))
  expect_identical(make_par(dat), make_par(explicit))
  expect_equal(nll_fun(make_par(dat), dat), nll_fun(make_par(explicit), explicit))
  set.seed(826)
  a <- nll_fun(make_par(dat), dat, simulate = TRUE)
  set.seed(826)
  b <- nll_fun(make_par(explicit), explicit, simulate = TRUE)
  expect_identical(a, b)
})

test_that("SD coefficients stay on log SD scale and profiles have RTMB intervals", {
  fit <- suppressWarnings(update(default_fit, F_settings = list(process = "rw", sd_form = ~age), silent = TRUE))
  coefficients <- fit$fixed_par[fit$fixed_par$par == "sd_beta_f", ]
  expect_equal(coefficients$est, unname(as.list(fit$sdrep, "Estimate")$sd_beta_f))
  expect_true(all(coefficients$se_scale == "log SD coefficient"))
  expect_equal(sort(unique(fit$pop$sd_F$age)), AGES)
  expect_true(all(fit$pop$sd_F$est > 0))
  expect_true(all(c("se", "lwr", "upr") %in% names(fit$pop$sd_F)))
})
