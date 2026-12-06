abundance_mortality_data <- function(process = "off", form = ~ 0 + density_dependent(N),
                                     breaks = 3:7, ...) {
  make_test_dat(
    years = 1983:1989, ages = 2:6,
    N_settings = list(process = "off"),
    F_settings = list(process = "off", mu_form = ~ 1),
    M_settings = list(process = process, mu_form = form, mu_supplied = ~ I(.3),
      age_breaks = breaks),
    index_settings = list(q_form = ~ 1), ...
  )
}

test_that("abundance-dependent mortality uses January numbers at the focal age, including the plus group", {
  projection <- list(n_proj = 1L, catch = .005)
  # With no M deviations, several ages may share a baseline without sharing M.
  dat <- abundance_mortality_data(breaks = c(2, 7), proj_settings = projection)
  p <- make_par(dat)
  p$beta_cov[] <- .08
  obj <- RTMB::MakeADFun(function(p) nll_fun(p, dat), p, silent = TRUE)
  r <- obj$report()
  expected <- .3 * r$N ^ p$beta_cov[[1]]
  expected[1L, ] <- .3
  expect_equal(r$mu_M, expected)
  expect_equal(r$M, expected)

  # Both surviving components enter the age-6+ abundance. The mortality
  # applied to that bin uses their combined numbers in the following January.
  entrants <- r$N[, "5"] * exp(-r$Z[, "5"])
  residents <- r$N[, "6"] * exp(-r$Z[, "6"])
  plus <- head(entrants + residents, -1L)
  expect_equal(unname(r$N[-1L, "6"]), unname(plus))
  y <- which(dat$is_proj)
  catch <- r$N[y, ] * r$F[y, ] / r$Z[y, ] * -expm1(-r$Z[y, ])
  expect_equal(sum(catch * r$W_catch[y, ]), projection$catch, tolerance = 1e-6)

  # Include the dependence of later abundance on earlier mortality when
  # differentiating the joint likelihood with respect to the shared slope.
  pos <- which(names(obj$par) == "beta_cov")
  step <- numeric(length(obj$par))
  step[pos] <- 1e-5
  fd <- (obj$fn(obj$par + step) - obj$fn(obj$par - step)) / 2e-5
  expect_equal(as.numeric(obj$gr(obj$par))[pos], as.numeric(fd), tolerance = 1e-5)
  baseline <- abundance_mortality_data(form = NULL, breaks = c(2, 7), proj_settings = projection)
  p$beta_cov[] <- 0
  expect_equal(nll_fun(p, dat), nll_fun(p[names(make_par(baseline))], baseline))
})

test_that("abundance feedback preserves absolute M states in simulation and projections", {
  for (process in c("ar1", "rw")) {
    dat <- abundance_mortality_data(process = process, proj_settings = list(n_proj = 2L, F_mult = .8))
    p <- make_par(dat)
    p$log_sd_m <- log(.1)
    set.seed(708)
    no_effect <- nll_fun(p, dat, simulate = TRUE)
    p$beta_cov[] <- .08
    set.seed(708)
    with_effect <- nll_fun(p, dat, simulate = TRUE)
    draw <- intersect(names(p), names(with_effect))
    p[draw] <- with_effect[draw]
    r <- RTMB::MakeADFun(function(p) nll_fun(p, dat), p, silent = TRUE)$report()
    expected <- .3 * r$N ^ p$beta_cov[[1]]
    expected[1L, ] <- .3
    expect_equal(r$mu_M, expected)
    expect_equal(r$M[, "2"], expected[, "2"])
    ys <- rownames(with_effect$log_m)
    ages <- dat$M_settings$age_block_start
    expect_equal(unname(log(r$M[ys, ages])), unname(with_effect$log_m))
    shift <- log(expected[ys, ages] / .3)
    if (process == "rw") shift <- sweep(shift, 2, shift[1L, ], "-")
    expect_equal(unname(with_effect$log_m - no_effect$log_m), unname(shift))
  }
  expect_error(abundance_mortality_data(process = "ar1", breaks = c(2, 7)),
    "age_breaks|separate M state|block")
  expect_error(make_test_dat(N_settings = list(mu_form = ~ density_dependent(N))), "q_form|M_settings")
})

test_that("same-year recruitment uses spawning biomass after focal-age mortality", {
  d <- cod_obs
  d$maturity$obs[d$maturity$age == 2] <- 0
  d$maturity$spawn_time <- .4
  rec <- list(process = "off", mu_form = ~ bh(ssb, lag = 0))
  dat <- abundance_mortality_data(data = d, R_settings = rec,
    proj_settings = list(n_proj = 1L, F_mult = .8))
  p <- make_par(dat)
  p$beta_cov[] <- .08
  r <- RTMB::MakeADFun(function(p) nll_fun(p, dat), p, silent = TRUE)$report()
  years <- dat$rec$eligible
  S_total <- r$S_total[years]
  expected <- exp(p$log_sr_alpha) * S_total / (1 + exp(p$log_sr_beta) * S_total)
  expect_equal(unname(r$R[years]), unname(expected))
  expect_error(abundance_mortality_data(data = d, R_settings = rec,
    proj_settings = list(n_proj = 1L, catch = .005)), "zero-lag.*circular")
})

test_that("age abundance and whole-stock biomass can contribute separately to mortality", {
  dat <- abundance_mortality_data(form = ~ 0 + density_dependent(N) + density_dependent(B_total))
  p <- make_par(dat)
  p$beta_cov["M:density_dependent(N)"] <- .08
  p$beta_cov["M:density_dependent(B_total)"] <- -.04
  r <- RTMB::MakeADFun(function(p) nll_fun(p, dat), p, silent = TRUE)$report()
  expected <- .3 * r$N ^ .08 * rowSums(r$N * r$W) ^ -.04
  expected[1L, ] <- .3
  expect_equal(r$M, expected)
})
