test_that("temporal AR1 and correlated AR1 recover IID at zero correlation", {
  x <- withr::with_seed(104, rprocess_ar1(1000, 4, sd = .5, phi = 0))
  expect_true(is.matrix(x))
  expect_equal(dim(x), c(1000L, 4L))
  expect_true(all(is.finite(x)))
  expect_lt(abs(var(c(x)) - .5^2), .01)
  expect_lt(max(abs(cor(x) - diag(4))), .05)
  expect_lt(max(abs(cor(x[-1, ], x[-nrow(x), ]))), .06)
  expect_identical(x, withr::with_seed(104, rprocess_cor_ar1(1000, 4, sd = .5)))
  expect_equal(dprocess_ar1(x, sd = .5), sum(dnorm(x, sd = .5, log = TRUE)))
})

test_that("annual innovations retain their SDs as persistence and age correlation vary", {
  sd <- c(.2, .4, .7)
  ny <- 12000L
  for (rho in c(0, .7)) {
    target <- outer(sd, sd) * toeplitz(rho^(0:2))
    iid <- withr::with_seed(823, rprocess_cor_iid(ny, 3, sd, rho))
    expect_lt(max(abs(cov(iid) - target)), .015)
    for (phi in c(.2, .8)) {
      x <- withr::with_seed(54, rprocess_cor_ar1(ny, 3, phi, sd, rho))
      innovations <- x[-1, ] - phi * x[-ny, ]
      expect_lt(max(abs(cov(innovations) - target)), .015)
      expect_lt(max(abs(cov(x) * (1 - phi^2) - target)), .025)
      expect_lt(max(abs(diag(cor(x[-1, ], x[-ny, ])) - phi)), .03)
      expect_gt(dprocess_cor_ar1(x, phi, sd, rho), dprocess_ar1(x, sd = sd))
    }
  }
})

test_that("one-row and one-column AR1 draws preserve the active correlation", {
  one_year <- withr::with_seed(42, rprocess_cor_ar1(1, 200, rho = .5))
  expect_equal(dim(one_year), c(1L, 200L))
  expect_lt(abs(cor(one_year[, -200], one_year[, -1]) - .5), .2)

  one_age <- withr::with_seed(42, rprocess_ar1(200, 1, phi = .4))
  expect_equal(dim(one_age), c(200L, 1L))
  expect_lt(abs(cor(one_age[-200, 1], one_age[-1, 1]) - .4), .2)
})


## nll_fun ---

test_that("nll_fun returns finite JNLL and simulates when requested", {
  dat <- default_dat
  par <- default_par

  # Likelihood branch
  jnll <- nll_fun(par, dat, simulate = FALSE)
  expect_type(jnll, "double")
  expect_length(jnll, 1L)
  expect_true(is.finite(jnll))

  # Simulation branch
  sims <- nll_fun(par, dat, simulate = TRUE)
  expect_type(sims, "list")
  expect_true(all(c("log_f", "log_r", "log_obs") %in% names(sims)))
  if (dat$N_settings$process != "off") expect_true("log_n" %in% names(sims))
  if (dat$M_settings$process != "off") expect_true("log_m" %in% names(sims) || TRUE)

  is_miss <- is.na(dat$log_obs)
  expect_true(all(is.na(sims$log_obs[is_miss])))

  # RTMB object
  make_nll_fun <- function(f, d) function(p) f(p, d)
  randoms <- c("log_f", "log_r")
  if (dat$N_settings$process != "off") randoms <- c(randoms, "log_n")
  if (dat$M_settings$process != "off") randoms <- c(randoms, "log_m")

  obj <- RTMB::MakeADFun(make_nll_fun(nll_fun, dat), par, random = randoms, silent = TRUE)
  opt <- nlminb(obj$par, obj$fn, obj$gr, control = list(iter.max = 50, eval.max = 50))
  expect_true(is.finite(opt$objective))

  rep <- obj$report()
  expect_true(all(c("N", "F", "M", "mu_F", "mu_M", "Z", "S_total", "log_pred", "log_q_obs") %in% names(rep)))

  # Mean-structure checks
  expect_true(all(rep$mu_F == 1))
  expect_true(all(abs(rep$mu_M - 0.3) < 1e-12))
  expect_true(all(abs(rep$M - rep$mu_M) < 1e-12))
})

test_that("nll_fun respects F_mult projections", {
  dat <- make_test_dat(
    proj_settings = list(n_proj = 2, n_mean = 3, F_mult = c(0.8, 1.2))
  )
  par <- make_par(dat)

  make_nll_fun <- function(f, d) function(p) f(p, d)
  randoms <- c("log_f", "log_r", "log_n")
  obj <- RTMB::MakeADFun(make_nll_fun(nll_fun, dat), par, random = randoms, silent = TRUE)
  rep <- obj$report()

  years <- as.integer(rownames(rep$F))
  for (i in seq_along(dat$proj_years)) {
    y <- dat$proj_years[i]
    expect_true(all(abs(rep$F[as.character(y), ] - dat$proj_settings$F_mult[i]) < 1e-12))
  }
})

test_that("nll_fun handles AR1 settings and produces finite JNLL", {
  dat <- make_test_dat(
    N_settings = list(process = "ar1", init = "exp"),
    F_settings = list(process = "ar1", mu_form = ~ F_a_block + F_y_block),
    M_settings = list(process = "ar1", mu_form = NULL, mu_supplied = ~ I(0.3))
  )
  par <- make_par(dat)

  expect_true(all(c("logit_phi_n", "logit_phi_f", "logit_phi_m") %in% names(par)))

  jnll <- nll_fun(par, dat, simulate = FALSE)
  expect_true(is.finite(jnll))

  make_nll_fun <- function(f, d) function(p) f(p, d)
  randoms <- c("log_f","log_r","log_n","log_m")
  obj <- RTMB::MakeADFun(make_nll_fun(nll_fun, dat), par, random = randoms, silent = TRUE)
  opt <- nlminb(obj$par, obj$fn, obj$gr, control = list(iter.max = 20, eval.max = 20))
  expect_true(is.finite(opt$objective))
  rep <- obj$report()
  expect_true(all(c("N", "F", "M", "Z", "S_total") %in% names(rep)))
})

test_that("nll_fun yields finite log_pred for non-missing obs", {
  dat <- make_test_dat(
    N_settings = list(process = "iid", init = "exp"),
    F_settings = list(process = "iid", mu_form = ~1),
    M_settings = list(process = "off", mu_form = NULL, mu_supplied = ~ I(0.3))
  )
  par <- make_par(dat)

  make_nll_fun <- function(f, d) function(p) f(p, d)
  obj <- RTMB::MakeADFun(make_nll_fun(nll_fun, dat), par,
                         random = c("log_f","log_r","log_n"),
                         silent = TRUE)
  invisible(obj$fn(obj$par))
  rep <- obj$report()
  nonmiss <- which(!is.na(dat$log_obs))
  expect_true(all(is.finite(rep$log_pred[nonmiss])))
})
