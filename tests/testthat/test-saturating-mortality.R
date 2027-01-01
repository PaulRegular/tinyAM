saturating_M_data <- function(form, process = "off", breaks = 3:6, data = cod_obs, ...) {
  make_test_dat(data = data, years = 2000:2006, ages = 2:6,
    N_settings = list(process = "off"),
    F_settings = list(process = "off", mu_form = ~ 1),
    M_settings = list(mu_form = form, mu_supplied = ~ I(.2), process = process,
      first_dev_year = 2003, age_breaks = breaks),
    index_settings = list(q_form = ~ 1), ...)
}

test_that("mortality midpoints are fixed or estimated by predictor", {
  H <- 10
  type <- "saturating"
  d <- saturating_M_data(~ 0 + density_dependent(N, type = type, x50 = H) +
    density_dependent(biomass, type = type) + density_dependent(B, type = type, x50 = NULL))
  terms <- d$covariate_terms$M
  p <- make_par(d)
  expect_identical(terms[[1]]$x50, H)
  expect_null(terms[[1]]$midpoint)
  expect_identical(terms[[2]]$midpoint, 1L)
  expect_identical(terms[[3]]$midpoint, 2L)
  expect_named(p$log_M_x50, names(p$beta_cov)[2:3])
  expect_true(all(is.finite(p$log_M_x50)) && all(p$beta_cov[2:3] != 0))
  power <- saturating_M_data(~ 0 + density_dependent(biomass))
  explicit <- saturating_M_data(~ 0 + density_dependent(B_total, type = "power"))
  expect_identical(make_par(power), make_par(explicit))
  expect_identical(power$covariate_terms, explicit$covariate_terms)
  for (invalid in list(0, -1, NA_real_, c(1, 2), Inf, "10")) {
    expect_error(saturating_M_data(~ 0 + density_dependent(N, type = type, x50 = invalid)), "x50")
  }
  expect_error(saturating_M_data(~ 0 + density_dependent(B, type = "sat")), "type")
  expect_error(saturating_M_data(~ 0 + density_dependent(B, x50 = NULL)), "x50")
  expect_error(saturating_M_data(~ 0 + density_dependent(B, type = type, by = age)), "by")
  expect_error(saturating_M_data(~ 0 + density_dependent(biomass) +
    density_dependent(B_total, type = type)), "Redundant")
  expect_error(saturating_M_data(~ 0 + density_dependent(B, type = type),
    "ar1", breaks = c(2, 7)), "separate M state")

  survey <- function(form) make_test_dat(years = 2000:2006, ages = 2:6,
    index_settings = list(q_form = form))
  alias <- survey(~ q_block + density_dependent(N, by = q_block, type = "power"))
  expect_identical(alias$q_power, survey(~ q_block + q_power(N, by = q_block))$q_power)
  expect_error(survey(~ q_block + density_dependent(N, type = type)), "only supports")
})

test_that("a bounded mortality term has its specified midpoint and a zero-effect baseline", {
  baseline <- saturating_M_data(NULL)
  par <- make_par(baseline)
  report <- RTMB::MakeADFun(function(p) nll_fun(p, baseline), par, silent = TRUE)$report()
  # The initial recruitment is a boundary value and does not depend on M.
  H <- report$N[1, 1]
  d <- saturating_M_data(~ 0 + density_dependent(N, type = "saturating", x50 = H))
  p <- make_par(d)
  expect_null(p$log_M_x50)
  p$beta_cov[] <- 0
  expect_equal(nll_fun(p, d), nll_fun(par, baseline))
  p$beta_cov[] <- -log(4)
  r <- RTMB::MakeADFun(function(p) nll_fun(p, d), p, silent = TRUE)$report()
  expect_equal(unname(r$M[1, 1]), .1)
  expected <- .2 * exp(-log(4) * r$N / (H + r$N))
  expect_equal(r$M, expected)
})

test_that("mixed mortality terms transform the whole ratio once and propagate derivatives", {
  d <- cod_obs
  d$pop_covariates$prey <- exp(sin(d$pop_covariates$year))
  d$pop_covariates$prey_sd <- .1
  dat <- saturating_M_data(~ 0 + density_dependent(prey / biomass, type = "saturating") +
    density_dependent(B_total, type = "saturating", x50 = 20) + density_dependent(N),
    data = d, covariate_settings = list(prey = list(process = "rw", process_scale = "log")),
    proj_settings = list(n_proj = 1L, catch = .005))
  p <- make_par(dat)
  p$beta_cov[] <- c(.25, -.4, .02)
  p$log_M_x50[] <- log(.04)
  obj <- RTMB::MakeADFun(function(p) nll_fun(p, dat), p, silent = TRUE)
  r <- obj$report()
  total <- rowSums(r$N * r$W)
  ratio <- exp(r$covariate_state[, "prey"]) / total
  expected <- .2 * r$N^.02 * exp(.25 * ratio / (.04 + ratio) - .4 * total / (20 + total))
  expected[1L, ] <- .2 * r$N[1L, ]^.02
  expect_equal(r$M, expected)
  y <- which(dat$is_proj)
  catch <- r$N[y, ] * r$F[y, ] / r$Z[y, ] * -expm1(-r$Z[y, ])
  expect_equal(sum(catch * r$W_catch[y, ]), .005, tolerance = 1e-6)
  grad <- as.numeric(obj$gr(obj$par))
  for (i in which(names(obj$par) %in% c("beta_cov", "log_M_x50"))) {
    h <- numeric(length(grad))
    h[i] <- 1e-5
    fd <- (obj$fn(obj$par + h) - obj$fn(obj$par - h)) / 2e-5
    expect_equal(grad[i], as.numeric(fd), tolerance = 1e-5)
  }
})

test_that("saturating biomass and prey ratios use the initial year for effects and midpoint starts", {
  d <- cod_obs
  d$pop_covariates$prey <- exp(sin(d$pop_covariates$year))
  d$pop_covariates$prey_sd <- .1
  dat <- make_test_dat(data = d, years = 2000:2006, ages = 2:20,
    N_settings = list(process = "iid", init = "latent"),
    M_settings = list(mu_supplied = ~ I(.2), mu_form = ~ 0 +
      density_dependent(B_total, type = "saturating") +
      density_dependent(prey / biomass, type = "saturating", x50 = .04)),
    covariate_settings = list(prey = list(process = "rw", process_scale = "log")))
  p <- make_par(dat)
  p$beta_cov[] <- c(-.4, .25)
  r <- RTMB::MakeADFun(function(p) nll_fun(p, dat), p, silent = TRUE)$report()
  H <- exp(p$log_M_x50[[1L]])
  expect_equal(log(H), median(log(r$B_total)))
  ratio <- exp(r$covariate_state[, "prey"]) / r$B_total
  expected <- .2 * exp(-.4 * r$B_total / (H + r$B_total) + .25 * ratio / (.04 + ratio))
  expect_equal(r$M[, 1L], expected)
})

test_that("bounded feedback preserves delayed mortality states and spawning-time alignment", {
  d <- cod_obs
  d$maturity$obs[d$maturity$age == 2] <- 0
  d$maturity$spawn_time <- .25
  R <- list(process = "off", mu_form = ~ bh(ssb, lag = 0))
  expect_error(saturating_M_data(~ 0 + density_dependent(abundance, type = "saturating"),
    data = d, R_settings = R), "circular")
  for (process in c("ar1", "rw")) {
    dat <- saturating_M_data(~ 0 + density_dependent(B, type = "saturating", x50 = 5),
      process, data = d, R_settings = R, proj_settings = list(n_proj = 2, F_mult = .8))
    p <- make_par(dat)
    p$beta_cov[] <- 0
    base <- withr::with_seed(783, nll_fun(p, dat, simulate = TRUE))
    p$beta_cov[] <- -.25
    draw <- withr::with_seed(783, nll_fun(p, dat, simulate = TRUE))
    p$log_m <- draw$log_m
    r <- RTMB::MakeADFun(function(p) nll_fun(p, dat), p, silent = TRUE)$report()
    B <- r$N * r$W
    shift <- -.25 * B / (5 + B)
    shift[1L, ] <- 0
    expect_equal(r$mu_M, .2 * exp(shift))
    years <- rownames(draw$log_m)
    ages <- dat$M_settings$age_block_start
    delta <- shift[years, ages]
    if (process == "rw") delta <- sweep(delta, 2, delta[1L, ], "-")
    expect_equal(unname(draw$log_m - base$log_m), unname(delta))
    expect_equal(unname(r$M[years, ages]), unname(exp(draw$log_m)))
    S <- r$S_total[dat$rec$eligible]
    expected <- exp(p$log_sr_alpha) * S / (1 + exp(p$log_sr_beta) * S)
    expect_equal(unname(r$R[dat$rec$eligible]), unname(expected))
  }
})
