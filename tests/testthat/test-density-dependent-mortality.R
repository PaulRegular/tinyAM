abundance_mortality_data <- function(process = "off", form = ~ 0 + density_dependent(N),
                                     breaks = 3:7, first = NULL, order = NULL, ...) {
  make_test_dat(
    years = 1983:1989, ages = 2:6,
    N_settings = list(process = "off"),
    F_settings = list(process = "off", mu_form = ~ 1),
    M_settings = list(process = process, mu_form = form, mu_supplied = ~ I(.3),
      age_breaks = breaks, first_dev_year = first, order = order),
    index_settings = list(q_form = ~ 1), ...
  )
}

initial_mortality_data <- function(form, init = "latent", data = cod_obs, ...) {
  make_test_dat(data = data, years = 1983:1989, ages = 2:20,
    N_settings = list(process = "off", init = init),
    F_settings = list(process = "off", mu_form = ~ 1),
    M_settings = list(process = "off", mu_form = form, mu_supplied = NULL),
    index_settings = list(q_form = ~ 1), ...)
}

test_that("initial mortality and survival are invariant to biomass predictor units", {
  dat <- initial_mortality_data(~ 1 + density_dependent(B_total))
  expect_null(dat$plus_ages)
  p <- make_par(dat)
  p$mu_m[] <- log(.3)
  baseline <- initial_mortality_data(~ 1)
  expect_equal(nll_fun(p, dat), nll_fun(p[names(make_par(baseline))], baseline))

  p$beta_cov[] <- -.15
  obj <- RTMB::MakeADFun(function(p) nll_fun(p, dat), p, silent = TRUE)
  r <- obj$report()
  m <- .3 * r$B_total^-.15
  expect_equal(r$M[, 1L], m)
  expect_equal(r$mu_M, r$M)
  expect_equal(r$Z, r$F + r$M)
  expect_equal(r$N[2L, 2L], r$N[1L, 1L] * exp(-r$F[1L, 1L] - m[[1L]]))

  # Convert only the predictor to kt. Keep weights, observations and units of
  # the reported population quantities unchanged.
  totals <- .log_stock_totals
  local_mocked_bindings(.log_stock_totals = function(log_numbers, weights = NULL) {
    totals(log_numbers, weights) - log(1000)
  })
  p$mu_m[] <- p$mu_m + p$beta_cov * log(1000)
  kt <- RTMB::MakeADFun(function(p) nll_fun(p, dat), p, silent = TRUE)
  expect_equal(kt$fn(), obj$fn())
  expect_equal(kt$report(), r)
})

test_that("abundance-dependent mortality uses January numbers at the focal age, including the plus group", {
  projection <- list(n_proj = 1L, catch = .005)
  # With no M deviations, several ages may share a baseline without sharing M.
  dat <- abundance_mortality_data(breaks = c(2, 7), proj_settings = projection)
  p <- make_par(dat)
  p$beta_cov[] <- .08
  obj <- RTMB::MakeADFun(function(p) nll_fun(p, dat), p, silent = TRUE)
  r <- obj$report()
  expected <- .3 * r$N ^ p$beta_cov[[1]]
  expect_equal(r$mu_M, expected)
  expect_equal(r$M, expected)
  # Exponential initialization can evaluate focal-age feedback sequentially.
  survivors <- r$N[1L, ] * exp(-r$Z[1L, ])
  expect_equal(unname(r$N[1L, -1L]), unname(head(survivors, -1L)))
  expect_equal(r$N_plus[1L, 1L] / r$N[1L, "6"], -expm1(-r$Z[1L, "6"]))
  replay <- tinyAM:::.population_states(p, dat, r$Z, F = r$F, M = r$M,
    covariate_state = list(), mortality_final = TRUE)
  expect_equal(exp(replay$log_N), r$N)
  expect_equal(replay$Z, r$Z)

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
  for (process in c("ar1", "rw", "arima")) for (first in c(1983L, 1985L)) {
    dat <- abundance_mortality_data(process = process, first = first,
      order = if (process == "arima") c(1, 1, 0),
      proj_settings = list(n_proj = 2L, F_mult = .8))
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
    expect_equal(r$mu_M, expected)
    expect_equal(r$M[, "2"], expected[, "2"])
    ys <- rownames(with_effect$log_m)
    ages <- dat$M_settings$age_block_start
    expect_equal(unname(log(r$M[ys, ages])), unname(with_effect$log_m))
    shift <- log(expected[ys, ages] / .3)
    if (process %in% c("rw", "arima")) shift <- sweep(shift, 2, shift[1L, ], "-")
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
  # Only the total is circular under exponential initialization.
  expected[1L, ] <- .3 * r$N[1L, ] ^ .08
  expect_equal(r$M, expected)
})

test_that("initial age and stock effects use available January inputs, including ratio numerators", {
  d <- cod_obs
  d$pop_covariates$prey <- exp(sin(d$pop_covariates$year))
  d$pop_covariates$prey_sd <- .1
  dat <- initial_mortality_data(~ 1 + density_dependent(B) + density_dependent(N_total) +
      density_dependent(prey / biomass), data = d, init = "free",
    covariate_settings = list(prey = list(process = "rw", process_scale = "log")))
  p <- make_par(dat)
  p$beta_cov[] <- c(.05, -.12, .03)
  r <- RTMB::MakeADFun(function(p) nll_fun(p, dat), p, silent = TRUE)$report()
  ratio <- exp(r$covariate_state[, "prey"]) / r$B_total
  expect_equal(r$M, r$B^.05 * r$N_total^-.12 * ratio^.03)

  d$weight$obs[d$weight$year == 1983 & d$weight$age == 3] <- 0
  expect_error(initial_mortality_data(~ 1 + density_dependent(B), data = d), "positive stock weights")
})

test_that("a split plus group delays only terms needing unknown initial weights", {
  dat <- make_test_dat(years = 1983:1989, ages = 2:6, N_settings = list(init = "latent"),
    M_settings = list(mu_form = ~ 0 + density_dependent(N_total) + density_dependent(B_total)))
  terms <- dat$covariate_terms$M
  expect_equal(min(terms[[1L]]$year), 1L)
  expect_equal(min(terms[[2L]]$year), 2L)
  p <- make_par(dat)
  p$beta_cov[] <- c(.05, -.12)
  r <- RTMB::MakeADFun(function(p) nll_fun(p, dat), p, silent = TRUE)$report()
  expected <- .2 * r$N_total^.05
  expected[-1L] <- expected[-1L] * r$B_total[-1L]^-.12
  expect_equal(r$M[, 1L], expected)
})
