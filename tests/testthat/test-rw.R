test_that("RW density contains only independent temporal increments", {
  x <- matrix(c(2, 2.5, 2.3, -4, -3, -2.8), 3, 2)
  increments <- x[-1, , drop = FALSE] - x[-nrow(x), , drop = FALSE]
  expected <- sum(dnorm(increments, 0, .4, log = TRUE))
  expect_equal(dprocess(x, sd = .4, phi = 1), expected)
  expect_equal(dprocess(sweep(x, 2, c(100, -50), "+"), sd = .4, phi = 1), expected)
  expect_equal(
    dprocess(x, sd = .4, phi = 1),
    sum(vapply(seq_len(ncol(x)), function(a) {
      dprocess(x[, a, drop = FALSE], sd = .4, phi = 1)
    }, numeric(1)))
  )
  expect_equal(dprocess(x[1, , drop = FALSE], sd = .4, phi = 1), 0)
  obj <- RTMB::MakeADFun(function(p) -dprocess(p$x, sd = .4, phi = 1), list(x = x), silent = TRUE)
  expect_equal(obj$fn(obj$par), -expected)
  expect_equal(as.numeric(obj$gr(obj$par)[c(1, 4)]), -increments[1, ] / .4^2)
})

test_that("one informative cell or increment retains its design dimensions", {
  drift <- ~ 0 + I(year - 2000)
  d <- make_test_dat(years = 2000:2001, ages = 2:3,
    F_settings = list(process = "rw", mu_form = drift, age_breaks = c(2, 4)),
    N_settings = list(process = "iid", mu_form = ~ 1),
    M_settings = list(age_breaks = c(2, 4)),
    proj_settings = list(n_proj = 2, F_mult = 1))
  checks <- .check_tam_structure(d)
  expect_identical(checks$status[match(c("F_modmat", "N_modmat"), checks$check)], c("pass", "pass"))

  d <- make_test_dat(years = 2000:2002, ages = 2:3,
    N_settings = list(process = "rw", mu_form = drift), M_settings = list(age_breaks = c(2, 4)))
  checks <- .check_tam_structure(d)
  expect_identical(checks$status[checks$check == "N_modmat"], "pass")
  expect_error(make_test_dat(years = 2000:2001, ages = 2:6,
    F_settings = list(process = "rw", age_breaks = c(2, 7),
      mu_form = ~ 0 + I(year - 2000) + I(year - 1999))),
    "not identifiable from RW increments")
})

test_that("RW N and M fits support warm starts, projections and shorter year ranges", {
  base <- evaluation_fit
  shorter <- head(base$dat$years, -1)
  for (process in c("N", "M")) {
    fit <- update(base,
      silent = TRUE,
      N_settings = list(process = if (process == "N") "rw" else "off", init = "exp"),
      F_settings = list(process = "rw", mu_form = NULL),
      M_settings = list(
        process = if (process == "M") "rw" else "off",
        mu_supplied = ~ I(.3), age_breaks = c(3, max(base$dat$ages))
      ),
      start_par = as.list(base$sdrep, "Estimate")
    )
    expect_true(is.finite(fit$opt$objective))
    expect_true(all(is.finite(fit$rep$N)))
    expect_false("log_mu_f" %in% names(fit$obj$par))
    expect_false(any(grepl("logit_phi", names(fit$obj$par))))
    projected <- update(fit,
      years = shorter,
      proj_settings = list(n_proj = 2, n_mean = 1, F_mult = 1),
      start_par = as.list(fit$sdrep, "Estimate"), silent = TRUE
    )
    states <- as.list(projected$sdrep, "Estimate")
    expect_true(is.finite(projected$opt$objective))
    expect_equal(rownames(states$log_f), as.character(shorter))
    if (process == "N") expect_equal(rownames(states$log_n), as.character(projected$dat$years[-1]))
    if (process == "M") expect_equal(rownames(states$log_m), as.character(projected$dat$M_settings$years))
    set.seed(271)
    sim <- sim_tam(projected, n = 1, par_uncertainty = "none", redraw_random = TRUE, progress = FALSE)
    expect_true(all(is.finite(sim$N$est)))
  }
})

test_that("RW draws start at zero and accumulate Normal increments", {
  expected <- withr::with_seed(429, t(replicate(5, rnorm(3, 0, .2))))
  draw <- withr::with_seed(429, rprocess(6, 3, sd = .2, phi = 1))
  expect_identical(draw[1, ], numeric(3))
  expect_equal(diff(draw), expected)
  expect_identical(rprocess(1, 3, phi = 1), matrix(0, 1, 3))
  expect_identical(dim(rprocess(4, phi = 1)), c(4L, 1L))

  # Assessment simulations condition on the fitted first row.
  x <- matrix(99, 6, 3, dimnames = list(2000:2005, 2:4))
  x[1, ] <- c(-2, 0, 3)
  fitted <- withr::with_seed(429, .rprocess_scaled(x, .2, "rw"))
  expect_identical(dimnames(fitted), dimnames(x))
  expect_equal(unname(fitted), sweep(draw, 2, x[1, ], "+"))
  first <- x[1, , drop = FALSE]
  expect_identical(.rprocess_scaled(first, .2, "rw"), first)
})

test_that("correlated AR1 retains the old joint likelihood at the converted annual SD", {
  x <- matrix(c(.2, -.1, .3, -.4, .5, .6), 3, 2)
  rho <- .3
  phi <- .6
  old_sd <- .4
  variance <- old_sd^2 / ((1 - rho^2) * (1 - phi^2))
  covariance <- variance * kronecker(toeplitz(rho^(0:1)), toeplitz(phi^(0:2)))
  expected <- -.5 * (length(x) * log(2 * pi) + as.numeric(determinant(covariance)$modulus) +
    drop(t(c(x)) %*% solve(covariance, c(x))))
  sd <- old_sd / sqrt(1 - rho^2)
  expect_equal(dprocess(x, sd = sd, phi = phi, rho = rho), expected, tolerance = 1e-10)

  # Draw the same innovations independently and propagate them through time.
  z <- withr::with_seed(49, matrix(rnorm(length(x)), 3, 2))
  draw <- z %*% chol(sd^2 * toeplitz(rho^(0:1)))
  draw[1, ] <- draw[1, ] / sqrt(1 - phi^2)
  for (y in 2:3) draw[y, ] <- draw[y, ] + phi * draw[y - 1L, ]
  expect_equal(withr::with_seed(49, rprocess(3, 2, sd = sd, phi = phi, rho = rho)), draw)
})

test_that("RW is accepted for N/F/M without AR parameters; retired process is rejected", {
  dat <- make_test_dat(
    years = 2000:2005, ages = 2:6,
    N_settings = list(process = "rw", init = "exp"),
    F_settings = list(process = "rw"), M_settings = list(process = "rw", mu_supplied = ~ I(.3))
  )
  expect_false(any(grepl("logit_phi", names(make_par(dat)))))
  expect_false(any(grepl("logit_phi", names(dat))))
  expect_identical(make_test_dat()$F_settings$process, "rw")
  for (setting in c("N_settings", "F_settings", "M_settings")) {
    args <- setNames(list(list(process = "approx_rw")), setting)
    expect_error(do.call(make_test_dat, args), "process must be one of")
  }
})

test_that("likelihood and simulation use RW residuals and preserve model boundaries", {
  density <- .dprocess_scaled
  simulator <- .rprocess_scaled
  densities <- draws <- list()
  local_mocked_bindings(
    .dprocess_scaled = function(x, sd, process, ...) {
      if (process == "rw") densities[[length(densities) + 1L]] <<- x
      density(x, sd, process, ...)
    },
    .rprocess_scaled = function(x, sd, process, ...) {
      out <- simulator(x, sd, process, ...)
      if (process == "rw") draws[[length(draws) + 1L]] <<- list(start = x[1, ], result = out)
      out
    }, .package = "tinyAM"
  )
  dat <- make_test_dat(
    years = 2000:2005, ages = 2:6,
    N_settings = list(process = "rw", init = "free"),
    F_settings = list(process = "rw", mu_form = ~ 0 + I(year - 2000)),
    M_settings = list(
      process = "rw", mu_form = ~ 0 + I(year - 2000),
      mu_supplied = ~ I(.3), first_dev_year = 2002, age_breaks = c(3, 6)
    ),
    proj_settings = list(n_proj = 2, n_mean = 1, F_mult = c(.8, 1.2))
  )
  par <- make_par(dat)
  par$log_mu_f[] <- .1
  par$mu_m[] <- .05
  par$log_f[] <- -1
  par$log_m[] <- -1.5
  par$log_n[] <- 2
  par$log_sd_f <- par$log_sd_m <- par$log_sd_n <- log(.1)
  expect_true(is.finite(nll_fun(par, dat)))
  expect_equal(lapply(densities, dim), list(c(length(dat$years), 1L),
    dim(par$log_n), dim(par$log_m), dim(par$log_f)))
  expect_equal(as.vector(densities[[1]]), unname(c(par$log_r0, par$log_r)))
  z <- local_observation_noise(dat)
  sims <- withr::with_seed(744, nll_fun(par, dat, simulate = TRUE))
  expect_equal(sims$log_f[1, ], par$log_f[1, ])
  expect_equal(sims$log_m[1, ], par$log_m[1, ])
  expect_equal(sims$log_n[1, ], par$log_n[1, ])
  expect_equal(sims$log_n0, par$log_n0)
  simulated_densities <- tail(densities, 3) # N, M, F
  expect_equal(unname(simulated_densities[[1]]), unname(draws[[3]]$result))
  expect_equal(unname(simulated_densities[[2]]), unname(draws[[2]]$result))
  expect_equal(unname(simulated_densities[[3]]), unname(draws[[1]]$result))
  shared <- intersect(names(par), names(sims))
  par[shared] <- sims[shared]
  rep <- RTMB::MakeADFun(function(p) nll_fun(p, dat), par, silent = TRUE)$report()
  expect_equal(
    unname(rep$F[dat$is_proj, ]),
    unname(sweep(exp(sims$log_f[rep(nrow(sims$log_f), 2), , drop = FALSE]), 1, c(.8, 1.2), "*"))
  )
  expect_equal(rep$M[as.character(2000:2001), ], rep$mu_M[as.character(2000:2001), ])
  expect_equal(rep$M[, "2"], rep$mu_M[, "2"])
  expect_equal(sims$log_obs, unname(rep$log_pred + z * rep$sd_obs))
})
