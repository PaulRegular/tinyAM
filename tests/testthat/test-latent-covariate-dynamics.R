test_that("latent covariate Laplace likelihood, gradients and smoothed states match Gaussian conditioning", {
  z <- c(.3, NA, -.6, .9, NA)
  se <- c(.15, NA, .22, .13, NA)
  i <- which(is.finite(z))
  T <- length(z)
  year <- seq_len(T)
  for (process in c("iid", "rw", "ar1")) {
    spec <- list(process = process, process_scale = "identity", y = z, se = se,
      mean_par = "level", sd_par = "log_sd", phi = -.4, state_par = "x")
    d <- list(years = year, covariates = list(env = spec))
    p <- list(level = .2, log_sd = log(.65), x = numeric(T - (process == "rw")))
    obj <- RTMB::MakeADFun(function(p) {
      out <- tinyAM:::.covariate_process(p, d)
      state <- out$state
      innovation <- out$innovation
      RTMB::REPORT(state)
      RTMB::REPORT(innovation)
      out$process_nll + out$observation_nll
    }, p, random = "x", silent = TRUE)
    # Independent analytic calculation, integrating the unobserved years as
    # well as the observed years. The RW's first year is a fixed parameter.
    cov <- switch(process,
      iid = diag(T),
      rw = outer(year - 1L, year - 1L, pmin),
      ar1 = spec$phi^abs(outer(year, year, "-")) / (1 - spec$phi^2))
    marginal <- function(par) {
      V <- exp(2 * par[2L]) * cov[i, i] + diag(se[i]^2)
      e <- z[i] - par[1L]
      sum(log(diag(chol(V)))) + (length(e) * log(2 * pi) + drop(crossprod(e, solve(V, e)))) / 2
    }
    expect_equal(as.numeric(obj$fn(obj$par)), as.numeric(marginal(obj$par)), tolerance = 1e-7)
    step <- diag(1e-5, 2)
    gradient <- vapply(seq_len(2), function(j)
      (marginal(obj$par + step[, j]) - marginal(obj$par - step[, j])) / 2e-5, numeric(1))
    expect_equal(as.numeric(obj$gr(obj$par)), gradient, tolerance = 1e-6)
    K <- exp(2 * p$log_sd) * cov
    V <- K[i, i] + diag(se[i]^2)
    expected <- p$level + drop(K[, i] %*% solve(V, z[i] - p$level))
    expect_equal(as.numeric(obj$report()$state), expected, tolerance = 1e-7)
    innovations <- switch(process,
      rw = c(NA, diff(expected)),
      iid = expected - p$level,
      ar1 = c((expected[1L] - p$level) * sqrt(1 - spec$phi^2),
        expected[-1L] - p$level - spec$phi * (expected[-T] - p$level)))
    expect_equal(as.numeric(obj$report()$innovation), innovations / exp(p$log_sd), tolerance = 1e-7)
    posterior <- K - K[, i] %*% solve(V, K[i, ])
    random_rows <- if (process == "rw") year[-1L] else year
    conditional_cov <- solve(as.matrix(obj$env$spHess(obj$env$last.par, random = TRUE)))
    expect_equal(unname(conditional_cov), unname(posterior[random_rows, random_rows]), tolerance = 1e-7)
  }
  # A finite theta may round to phi = +/-1 in machine arithmetic.
  # For zero states the only theta-dependent term is log(cosh(theta)).
  d$covariates$env$phi <- NULL
  d$covariates$env$phi_par <- "theta"
  d$covariates$env$mean <- 0
  d$covariates$env$sd <- 1
  obj <- RTMB::MakeADFun(function(p) {
    tinyAM:::.covariate_process(list(theta = p$theta, x = rep(0, T)), d)$process_nll
  }, list(theta = 0), silent = TRUE)
  for (theta in c(-32, -.7, 0, .6, 32)) {
    expect_equal(as.numeric(obj$fn(theta)), T * log(2 * pi) / 2 + log(cosh(theta)))
    expect_equal(as.numeric(obj$gr(theta)), tanh(theta))
  }
})

test_that("density feedback uses the same January biomass in fitting and simulation", {
  years <- 1983:1991
  data <- cod_obs
  pop <- data$pop_covariates
  pop$prey <- exp(.4 + sin(pop$year))
  pop$prey_sd <- .1 * pop$prey
  data$pop_covariates <- pop
  for (type in c("off", "ar1", "rw")) {
    dat <- make_test_dat(data = data, years = years, ages = 2:14,
      N_settings = list(process = "off"),
      F_settings = list(process = "off", mu_form = ~ 1),
      M_settings = list(process = type, mu_supplied = ~ I(.3),
        mu_form = ~ 0 + density_dependent(prey / B_total), age_breaks = c(2, 14)),
      covariate_settings = list(prey = list(process = "rw", process_scale = "log")),
      proj_settings = if (type == "off") list(n_proj = 1L, catch = .005) else
        list(n_proj = 1L, F_mult = .8))
    p <- make_par(dat)
    p$beta_cov[] <- -.15
    obj <- RTMB::MakeADFun(function(p) nll_fun(p, dat), p, silent = TRUE)
    rep <- obj$report()
    expected <- log(.3) + p$beta_cov[1L] *
      (rep$covariate_state[, "prey"] - log(rowSums(rep$N * rep$W)))
    expected[1L] <- log(.3)
    expect_equal(as.numeric(log(rep$mu_M[, 1L])), as.numeric(expected), tolerance = 1e-7)
    if (type == "off") {
      expect_equal(rep$mu_M, rep$M)
      y <- which(dat$is_proj)
      catch <- rep$N[y, ] * rep$F[y, ] / rep$Z[y, ] * -expm1(-rep$Z[y, ])
      expect_equal(sum(catch * rep$W_catch[y, ]), .005, tolerance = 1e-6)
    }
    set.seed(540)
    sim <- nll_fun(p, dat, simulate = TRUE)
    states <- intersect(names(p), names(sim))
    p[states] <- sim[states]
    replay <- RTMB::MakeADFun(function(p) nll_fun(p, dat), p, silent = TRUE)$report()
    expect_equal(as.numeric(replay$covariate_state[-1L, 1L]),
      as.numeric(sim[[dat$covariates$prey$state_par]]))
    expect_true(is.na(tail(sim$covariate_obs[, 1L], 1L)))
    expect_equal(as.numeric(log(replay$mu_M[-1L, 1L] / .3)), as.numeric(p$beta_cov[1L] *
      (replay$covariate_state[-1L, 1L] - log(replay$B_total[-1L]))), tolerance = 1e-7)
    if (type == "rw") {
      start <- make_par(dat)$log_m[1L, ]
      expect_equal(sim$log_m[1L, ], start, tolerance = 1e-7)
    }
  }
})

test_that("a shared annual covariate contributes its likelihood once, including in the null model", {
  data <- cod_obs
  years <- 1983:1990
  y <- seq_along(years) / 5
  data$pop_covariates$temp <- y[match(data$pop_covariates$year, years)]
  data$pop_covariates$temp_sd <- .1
  args <- list(data = data, years = years, ages = 2:14,
    N_settings = list(process = "off"),
    R_settings = list(process = "iid", mu_form = ~ 1),
    M_settings = list(process = "off", mu_form = NULL, mu_supplied = ~ I(.3)),
    F_settings = list(process = "off", mu_form = ~ 1),
    index_settings = list(q_form = ~ 1),
    proj_settings = list(n_proj = 2L, F_mult = 1))
  stock <- do.call(prepare_tam, args)
  args$covariate_settings <- list(temp = list(process = "ar1", sd = .2, phi = -.4, mean = .5))
  null <- do.call(prepare_tam, args)
  args$M_settings$mu_form <- ~ 0 + temp
  args$index_settings$q_form <- ~ 1 + temp
  linked <- do.call(prepare_tam, args)
  zero <- make_par(null)
  p <- make_par(linked)
  p[names(zero)] <- zero
  stock_par <- zero[names(make_par(stock))]
  env <- tinyAM:::.covariate_process(zero, null)
  fit_nll <- function(par, dat) {
    obj <- RTMB::MakeADFun(function(p) nll_fun(p, dat), par, silent = TRUE)
    unname(obj$fn(obj$par))
  }
  expect_equal(fit_nll(zero, null) - fit_nll(stock_par, stock),
    as.numeric(env$process_nll + env$observation_nll), tolerance = 1e-8)
  expect_equal(fit_nll(p, linked), fit_nll(zero, null), tolerance = 1e-8)

  # Changing the estimated trajectory in a year changes each predictor with
  # its own slope. In projection years the measurement likelihood stays empty.
  p$beta_cov[linked$covariate_terms$M[[1L]]$coef] <- -.25
  p$beta_cov[linked$covariate_terms$q[[1L]]$coef] <- .7
  state <- linked$covariates$temp$state_par
  values <- seq(-.5, .7, length.out = length(linked$years))
  p[[state]][] <- values
  rep <- RTMB::MakeADFun(function(p) nll_fun(p, linked), p, silent = TRUE)$report()
  expect_equal(as.numeric(rep$log_q_obs),
    unname(p$log_q + .7 * values[match(linked$obs$index$year, linked$years)]))
  expect_equal(as.numeric(log(rep$mu_M[, 1L] / .3)), -.25 * values)
  expect_true(all(is.na(linked$covariates$temp$y[linked$is_proj])))
  # Exercise the same conditional and process-redraw paths as sim_tam().
  fit <- list(dat = linked, obj = list(env = list(.random = c(state, "log_r"))))
  for (redraw in c(FALSE, TRUE)) {
    set.seed(132)
    sim <- tinyAM:::.sim_obs(fit, par_fun = function(fit) p, redraw_random = redraw)
    annual <- sim$covariates
    expect_equal(annual$year, linked$years)
    expect_equal(is.na(annual$obs), linked$is_proj)
    order <- match(sim$pop_covariates$year, annual$year)
    expect_equal(sim$pop_covariates$temp, annual$obs[order])
    expect_equal(sim$pop_covariates$temp_sd, annual$obs_sd[order])
    if (!redraw) expect_equal(annual$state, values)
    m <- sim$M[sim$M$age == min(linked$ages), ]
    expect_equal(log(m$est / .3), -.25 * annual$state[match(m$year, annual$year)])
  }
})

test_that("one annual trajectory reaches fishing, cohort survival and recruitment increments", {
  data <- cod_obs
  data$pop_covariates$temp <- sin(data$pop_covariates$year)
  data$pop_covariates$temp_sd <- .25
  dat <- make_test_dat(data = data, years = 1983:1991, ages = 2:14,
    N_settings = list(process = "off", mu_form = ~ 0 + temp),
    R_settings = list(process = "rw", mu_form = ~ 0 + temp),
    F_settings = list(process = "off", mu_form = ~ 1 + temp),
    M_settings = list(process = "off", mu_form = NULL, mu_supplied = ~ I(.3)),
    covariate_settings = list(temp = list(process = "iid", mean = 0, sd = 1)))
  p <- make_par(dat)
  x <- seq(-.7, 1.2, length.out = length(dat$years))
  p[[dat$covariates$temp$state_par]][] <- x
  p$beta_cov[dat$covariate_terms$N[[1L]]$coef] <- .15
  p$beta_cov[dat$covariate_terms$R[[1L]]$coef] <- -.2
  p$beta_cov[dat$covariate_terms$F[[1L]]$coef] <- .3
  rep <- RTMB::MakeADFun(function(p) nll_fun(p, dat), p, silent = TRUE)$report()
  years <- dat$rec$eligible
  expect_equal(as.numeric(log(rep$F[, 1L])), as.numeric(p$log_mu_f + .3 * x))
  expect_equal(as.numeric(log(rep$N[years, 2L]) - log(rep$N[years - 1L, 1L]) +
    rep$Z[years - 1L, 1L]), .15 * x[years])
  expect_equal(as.numeric(rep$rec_log_prediction - log(rep$N[years - 1L, 1L])),
    -.2 * (x[years] - x[years - 1L]))
})
