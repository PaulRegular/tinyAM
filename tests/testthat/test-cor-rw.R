test_that("correlated RW uses marginal increment SDs and the full Gaussian density", {
  x <- matrix(c(.1, .3, -.2, .4, .2, .8, -.1, .5, .7), 3, 3)
  sd <- c(.2, .4, .7)
  for (rho in c(-.6, 0, .7)) {
    covariance <- outer(sd, sd) * rho^abs(outer(1:3, 1:3, "-"))
    increments <- x[-1, ] - x[-3, ]
    expected <- sum(apply(increments, 1, function(z) {
      -.5 * (
        3 * log(2 * pi) + as.numeric(determinant(covariance)$modulus) +
          sum(z * solve(covariance, z)))
    }))
    expect_equal(tinyAM::dprocess(x, sd = sd, phi = 1, rho = rho), expected, tolerance = 1e-10)
    obj <- RTMB::MakeADFun(
      function(p) -tinyAM::dprocess(p$x, sd = exp(p$sd), phi = 1, rho = tanh(p$rho)),
      list(x = x, sd = log(sd), rho = atanh(rho)),
      silent = TRUE
    )
    expect_equal(obj$fn(), -expected, tolerance = 1e-10)
    expect_true(all(is.finite(obj$gr())))
  }
  expect_equal(dprocess(x, sd = .3, phi = 1, rho = 0), sum(dnorm(diff(x), sd = .3, log = TRUE)))
  expect_equal(dprocess(x[1, , drop = FALSE], sd = sd, phi = 1, rho = .6), 0)
})

test_that("correlated RW draws start at zero and preserve increment covariance", {
  sd <- c(.2, .4, .7)
  rho <- -.5
  draw <- withr::with_seed(162, tinyAM::rprocess(10001, 3, sd = sd, phi = 1, rho = rho))
  expect_identical(draw[1, ], numeric(3))
  covariance <- outer(sd, sd) * rho^abs(outer(1:3, 1:3, "-"))
  expect_lt(max(abs(cov(diff(draw)) - covariance)), .015)
  expect_identical(rprocess(1, 3, sd = sd, phi = 1, rho = rho), matrix(0, 1, 3))

  first <- matrix(c(-1, 2, 3), 1, 3, dimnames = list(NULL, c("2", "3", "4")))
  expect_identical(.rprocess_scaled(first, sd, "cor_rw", rho = rho), first)
})

test_that("correlated F RW is generative and retains the independent limit", {
  dat <- make_test_dat(F_settings = list(process = "cor_rw"))
  par <- make_par(dat)
  expect_true("atanh_rho_f" %in% names(par))
  independent <- dat
  independent$F_settings$process <- "rw"
  expect_equal(nll_fun(par, dat), nll_fun(par[setdiff(names(par), "atanh_rho_f")], independent))
  par$atanh_rho_f <- atanh(.4)
  par$log_f[1, ] <- -2
  set.seed(29)
  draw <- nll_fun(par, dat, simulate = TRUE)
  expect_equal(draw$log_f[1, ], par$log_f[1, ])
  par[intersect(names(par), names(draw))] <- draw[intersect(names(par), names(draw))]
  obj <- RTMB::MakeADFun(function(p) nll_fun(p, dat), par, silent = TRUE)
  expect_equal(obj$report()$F[!dat$is_proj, ], exp(draw$log_f))
  expect_true(is.finite(obj$fn()))
})

test_that("F correlation checks use each active group's estimate and variance", {
  obs <- cod_obs
  obs$catch <- rbind(transform(obs$catch, fleet = "Fixed"),
    transform(obs$catch, fleet = "Gillnet"), transform(obs$catch, fleet = "Trawl"))
  dat <- make_test_dat(data = obs, years = 2000:2005, ages = 2:6,
    F_settings = list(process = "cor_rw", cor_form = ~fleet,
      age_breaks = list(Fixed = c(2, 7), Gillnet = NULL, Trawl = NULL)))
  # The first fleet has one state and no age correlation to estimate.
  groups <- c("Gillnet", "Trawl")
  expect_identical(dat$F_cor$age$levels, groups)
  for (j in 1:2) {
    sdr <- list(par.fixed = c(log_sd_f = 0, atanh_rho_f = 0, atanh_rho_f = 0),
      cov.fixed = diag(9, 3))
    sdr$par.fixed[j + 1L] <- atanh(-.99)
    sdr$cov.fixed[j + 1L, j + 1L] <- .0001
    issues <- .age_correlation_advisories(list(dat = dat, sdrep = sdr))
    expect_setequal(issues$issue, c("F_increment_correlation_boundary", "F_increment_correlation_uncertainty"))
    expect_match(issues$detail[issues$issue == "F_increment_correlation_boundary"], groups[j])
    expect_match(issues$detail[issues$issue == "F_increment_correlation_uncertainty"], groups[-j])
  }
})

test_that("correlated F supports fitted uncertainty, warm starts and folds", {
  fit <- suppressWarnings(update(default_fit, F_settings = list(process = "cor_rw"), silent = TRUE))
  expect_true(is.finite(fit$opt$objective))
  expect_true("rho_f" %in% fit$fixed_par$par)
  refit <- suppressWarnings(update(fit,
    years = head(YEARS, -1),
    start_par = as.list(fit$sdrep, "Estimate"),
    proj_settings = list(n_proj = 1, n_mean = 1, F_mult = 1), silent = TRUE
  ))
  expect_true(is.finite(refit$opt$objective))
  expect_equal(refit$rep$F[nrow(refit$rep$F), ], refit$rep$F[nrow(refit$rep$F) - 1, ])
  expect_error(make_test_dat(M_settings = list(process = "cor_rw")), "age")
})
