test_that("zero age correlation recovers each independent population model", {
  prepare <- function(process) make_test_dat(
    years = 2001:2008, ages = 2:6,
    N_settings = list(process = process, sd_form = ~ factor(age)),
    F_settings = list(process = process, mu_form = if (.process_type(process) == "rw") NULL else ~ 1),
    M_settings = list(process = process, age_breaks = c(3, 5, 7), first_dev_year = 2003),
    proj_settings = list(n_proj = 3, F_mult = 1)
  )
  for (type in c("iid", "rw", "ar1")) {
    independent <- prepare(type)
    correlated <- prepare(paste0("cor_", type))
    p <- make_par(correlated)
    p$sd_beta_n[] <- c(-2, .1, -.1, .2)
    for (component in c("n", "f", "m")) {
      rho <- paste0(if (type == "rw") "atanh_rho_" else "logit_rho_", component)
      expect_identical(names(p[[rho]]), "age")
      p[[rho]][] <- if (type == "rw") 0 else -Inf
      expect_equal(length(p[[paste0("logit_phi_", component)]]), as.integer(type == "ar1"))
      expect_equal(unname(.process_correlations(p, correlated, toupper(component))$phi),
        switch(type, iid = 0, rw = 1, ar1 = .5))
      key <- paste0("log_", component)
      p[[key]][] <- seq(-.5, .5, length.out = length(p[[key]]))
    }
    plain <- p[!grepl("_rho_[nfm]$", names(p))]
    expect_equal(nll_fun(p, correlated), nll_fun(plain, independent), tolerance = 1e-10)
    draw <- withr::with_seed(42, nll_fun(p, correlated, simulate = TRUE))
    control <- withr::with_seed(42, nll_fun(plain, independent, simulate = TRUE))
    for (state in c("log_n", "log_f", "log_m")) {
      expect_equal(draw[[state]], control[[state]], tolerance = 1e-10)
    }
  }
})

test_that("age correlation needs two states and year persistence needs historical support", {
  expect_error(make_test_dat(N_settings = list(process = "cor")), "must be one of")
  for (type in c("cor_iid", "cor_rw", "cor_ar1")) {
    expect_error(make_test_dat(ages = 2:3, N_settings = list(process = type)), "two active age states")
    expect_error(make_test_dat(M_settings = list(process = type)), "age_breaks")
  }
  for (horizon in c(0, 3)) {
    dat <- make_test_dat(years = 2000:2005, ages = 2:6,
      M_settings = list(process = "cor_ar1", first_dev_year = 2005, age_breaks = c(3, 5, 7)),
      proj_settings = if (horizon) list(n_proj = horizon, F_mult = 1))
    p <- make_par(dat)
    expect_null(p$logit_phi_m)
    expect_identical(names(p$logit_rho_m), "age")
  }
})

test_that("projection years cannot supply the only random walk increments", {
  for (type in c("rw", "cor_rw")) {
    expect_error(make_test_dat(years = 2000:2005, ages = 2:6,
      M_settings = list(process = type, first_dev_year = 2005, age_breaks = c(3, 5, 7)),
      proj_settings = list(n_proj = 3, F_mult = 1)), "one historical increment")
    expect_error(make_test_dat(years = 2000:2001, ages = 2:6,
      N_settings = list(process = type),
      proj_settings = list(n_proj = 1, n_mean = 2, F_mult = 1)), "one historical increment")
  }
})

test_that("default correlated AR1 starts preserve the initial covariance without fitted values", {
  for (type in c("cor_ar1", "ar1", "cor_iid", "cor_rw")) {
    d <- make_test_dat(years = 2000:2005, ages = 2:6,
      N_settings = list(process = type),
      F_settings = list(process = type, mu_form = if (type == "cor_rw") NULL else ~ 1),
      M_settings = list(process = type, age_breaks = c(3, 5, 7)))
    p <- make_par(d)
    for (component in c("N", "F", "M")) {
      sd <- .process_sd(p, d, component)
      if (type == "cor_rw") {
        # Preserve optimizer order for near-zero variances in SAM-style fits.
        suffix <- tolower(component)
        pos <- match(paste0("log_sd_", suffix), names(p))
        expect_identical(names(p)[pos + 1L], paste0("atanh_rho_", suffix))
      }
      if (type == "cor_ar1") {
        rho <- .process_correlations(p, d, component)$rho
        expect_equal(unname(rho), 0.5)
        expect_equal(unname(sd^2 * (1 - rho^2)), 1)
      } else {
        expect_equal(unname(sd), 1)
      }
    }
  }
})

test_that("an age correlation shared among fleets is inactive in a singleton fleet", {
  d <- prepare_tam(sim_cod_obs, years = 1:8, ages = 2:6,
    F_settings = list(process = "cor_ar1", mu_form = ~ fleet,
      age_breaks = list(Gillnet = NULL, Longline = NULL, Trawl = c(2, 7))),
    index_settings = list(q_form = ~ survey))
  p <- make_par(d)
  expect_length(p$logit_rho_f, 1L)
  expect_equal(.process_correlations(p, d, "F", match("Trawl", d$fleets)), list(phi = .5, rho = 0))
  expect_equal(.process_correlations(p, d, "F", match("Gillnet", d$fleets)), list(phi = .5, rho = .5))
})
