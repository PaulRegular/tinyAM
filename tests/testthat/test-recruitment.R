test_that("default recruitment retains the original random-walk density and layout", {
  d <- make_test_dat()
  p <- make_par(d)
  r <- c(0, seq_len(length(d$years) - 1L) / 10)
  expect_equal(d$rec$type, "rw")
  expect_equal(.rec_scale(p, d)$phi, 1)
  expect_equal(ncol(d$rec$matrix), 0L)
  expect_equal(names(p$log_r), as.character(d$years[-1L]))
  expect_false("rec_beta" %in% names(p))
  expect_equal(
    tinyAM:::.rec_nll(r, tinyAM:::.rec_mean(p, d), p, d),
    -sum(dnorm(diff(r), 0, exp(p$log_sd_r), log = TRUE))
  )

  # Summing the log SD separately can shift the numerical Hessian in fits
  # with a variance near zero. Preserve the per-increment density calculation.
  p$log_sd_r <- log(.37)
  expect_identical(.rec_nll(r, .rec_mean(p, d), p, d),
    -sum(RTMB::dnorm(diff(r), 0, exp(p$log_sd_r), log = TRUE)))
})

test_that("recruitment IID and AR1 use normalized residual densities", {
  for (type in c("iid", "ar1")) {
    spec <- list(process = type, mu_form = ~1, sd = .3, phi = if (type == "ar1") .6 else NULL)
    d <- make_test_dat(N_settings = list(process = "off"), R_settings = spec)
    p <- make_par(d)
    p$rec_beta[] <- 2
    r <- seq_len(length(d$years)) / 10
    u <- r[-1L] - 2
    expect_equal(.rec_scale(p, d)$phi, if (type == "iid") 0 else .6)
    expected <- if (type == "iid") {
      -sum(dnorm(u, 0, .3, log = TRUE))
    } else {
      -dnorm(u[1], 0, .3 / sqrt(1 - .6^2), log = TRUE) - sum(dnorm(u[-1], .6 * head(u, -1), .3, log = TRUE))
    }
    expect_equal(unname(tinyAM:::.rec_nll(r, tinyAM:::.rec_mean(p, d), p, d)), expected)
    expect_false("log_sd_r" %in% names(p))
    expect_true(is.finite(nll_fun(p, d)))
  }
})

test_that("recruitment covariates come only from youngest-age population covariate rows", {
  obs <- tinyAM::cod_obs
  obs$pop_covariates$temp <- ifelse(obs$pop_covariates$age == min(AGES), sin(obs$pop_covariates$year), NA)
  d <- make_test_dat(data = obs, N_settings = list(process = "off"), R_settings = list(process = "rw", mu_form = ~temp))
  p <- make_par(d)
  p$rec_beta[] <- .4
  r <- seq_len(length(d$years)) / 10
  expect_equal(
    tinyAM:::.rec_nll(r, tinyAM:::.rec_mean(p, d), p, d),
    -sum(dnorm(diff(r) - .4 * diff(d$rec$data$temp), 0, 1, log = TRUE))
  )
  expect_error(make_test_dat(R_settings = list(process = "iid", mu_form = ~absent)), "covariates")
  expect_error(make_test_dat(data = obs, R_settings = list(process = "iid", mu_form = ~ offset(temp))), "offset")
  expect_error(make_test_dat(R_settings = list(process = "iid", mu_form = ~ iid(year) + ar1(year))), "residual process terms")
  expect_error(make_test_dat(R_settings = list(mu_form = ~ rw(age))), "residual process terms")
  expect_error(make_test_dat(R_settings = list(process = "iid", mu_form = ~ factor(year))), "saturated")
  expect_error(make_test_dat(R_settings = list(mu_form = ~ year * rw(year))), "additive")
})

test_that("Gaussian recruitment simulation keeps the anchor and residual convention", {
  for (type in c("iid", "ar1", "rw")) {
    spec <- list(process = type, mu_form = ~1, sd = .2, phi = if (type == "ar1") .5 else NULL)
    d <- make_test_dat(years = 2000:2006, ages = 2:6,
      N_settings = list(process = "off"), R_settings = spec,
      F_settings = list(process = "off", mu_form = ~ 1),
      M_settings = list(process = "off", mu_supplied = ~ I(.3)),
      proj_settings = list(n_proj = 2, F_mult = 1))
    p <- make_par(d)
    p$log_r0 <- 1
    if (!is.null(p$rec_beta)) p$rec_beta[] <- 2
    set.seed(912)
    actual <- .population_states(p, d, d$W * 0 + .3, simulate = TRUE)
    set.seed(912)
    noise <- stats::rnorm(length(d$years) - 1L)
    expected <- c(1, rep(NA_real_, length(noise)))
    for (i in seq_along(noise)) {
      mean <- switch(type, iid = 2, rw = expected[i],
        ar1 = if (i == 1L) 2 else 2 + .5 * (expected[i] - 2))
      sd <- if (type == "ar1" && i == 1L) .2 / sqrt(1 - .5^2) else .2
      expected[i + 1L] <- mean + sd * noise[i]
    }
    expect_equal(unname(actual$log_R), expected, tolerance = 1e-12)
    expect_equal(unname(actual$log_N[, 1L]), expected, tolerance = 1e-12)
    expect_equal(actual$log_R[1L], c(`2000` = p$log_r0))

    # The likelihood includes projections. Diagnostics recover only the
    # historical draws, including the first increment of a random walk.
    nll <- sum(noise^2 / 2 + log(.2 * sqrt(2 * pi)))
    if (type == "ar1") nll <- nll - log(1 - .5^2) / 2
    expect_equal(.rec_nll(actual$log_R, actual$log_mu_R, p, d), nll, tolerance = 1e-12)
    p$log_r[] <- actual$log_R[d$rec$eligible]
    d$.likelihood_component <- "process_innovations"
    expect_equal(as.numeric(nll_fun(p, d)), noise[!d$is_proj[-1L]], tolerance = 1e-12)
  }
})

test_that("stock-recruit curves and derivatives match their definitions", {
  p <- list(log_sr_alpha = log(4), log_sr_beta = log(.02))
  S <- c(1, 30, 100)
  for (type in c("bh", "ricker")) {
    expected <- if (type == "bh") 4 * S / (1 + .02 * S) else 4 * S * exp(-.02 * S)
    expect_equal(exp(tinyAM:::.rec_log_curve(log(S), p, list(type = type, variant = "standard"))), expected)
    obj <- RTMB::MakeADFun(function(p) sum(tinyAM:::.rec_log_curve(log(S), p, list(type = type, variant = "standard"))), p, silent = TRUE)
    expected_grad <- c(3, if (type == "bh") -sum(.02 * S / (1 + .02 * S)) else -sum(.02 * S))
    expect_equal(unname(obj$gr(obj$par)), matrix(expected_grad, 1), tolerance = 1e-10)
    for (s in S) {
      obj_S <- RTMB::MakeADFun(function(x) tinyAM:::.rec_log_curve(x$log_S, p, list(type = type, variant = "standard")),
        list(log_S = log(s)),
        silent = TRUE
      )
      expected_S <- if (type == "bh") 1 / (1 + .02 * s) else 1 - .02 * s
      expect_equal(as.numeric(obj_S$gr(obj_S$par)), expected_S, tolerance = 1e-10)
    }
  }
})

test_that("stock-recruit boundaries and lags align by year", {
  for (lag in c(1L, 2L, 4L)) {
    d <- make_test_dat(
      years = 1983:1995, ages = 2:8,
      N_settings = list(process = "off"), R_settings = list(process = "iid", mu_form = as.formula(substitute(~ bh(ssb, lag = L), list(L = lag))))
    )
    p <- make_par(d)
    expect_equal(names(p$log_r), as.character(d$years[seq.int(max(2L, lag + 1L), 13L)]))
    expect_equal(length(p$log_r_init), max(0L, lag - 1L))
    obj <- RTMB::MakeADFun(function(p) nll_fun(p, d), p, silent = TRUE)
    expect_true(is.finite(obj$fn()))
    shortened <- make_test_dat(
      years = 1983:1990, ages = 2:8,
      N_settings = d$N_settings, R_settings = d$R_settings
    )
    p$log_r[] <- seq_along(p$log_r)
    start <- tinyAM:::.merge_start_par(make_par(shortened), p)
    expect_equal(start$log_r, p$log_r[names(start$log_r)])
  }
})

test_that("simulated recruitment uses parent SSB from the same population", {
  for (type in c("bh", "ricker")) {
    for (process in c("iid", "ar1")) {
      for (n_process in c("off", "iid")) {
        spec <- list(
          process = process, mu_form = as.formula(paste0("~ ", type, "(ssb)")),
          sd = .2, phi = if (process == "ar1") .4 else NULL
        )
        d <- make_test_dat(
          years = 1983:1995, ages = 2:8,
          N_settings = list(process = n_process), R_settings = spec,
          proj_settings = list(n_proj = 2, n_mean = 2, F_mult = 1)
        )
        p <- make_par(d)
        set.seed(713)
        simulated <- nll_fun(p, d, simulate = TRUE)
        p[names(simulated)[names(simulated) %in% names(p)]] <- simulated[names(simulated) %in% names(p)]
        report <- RTMB::MakeADFun(function(p) nll_fun(p, d), p, silent = TRUE)$report()
        states <- tinyAM:::.population_states(p, d, report$Z)
        i <- d$rec$eligible
        S <- report$S_total[i - 2L]
        alpha <- exp(p$log_sr_alpha)
        beta <- exp(p$log_sr_beta)
        expected <- log(if (type == "bh") alpha * S / (1 + beta * S) else alpha * S * exp(-beta * S))
        expect_equal(unname(states$log_mu_R[i]), unname(expected))
        expect_equal(unname(report$rec_log_parent), unname(log(S)))
        u <- log(report$R[i]) - expected
        density <- if (process == "iid") {
          -sum(dnorm(u, 0, .2, log = TRUE))
        } else {
          -dnorm(u[1L], 0, .2 / sqrt(1 - .4^2), log = TRUE) -
            sum(dnorm(tail(u, -1L), .4 * head(u, -1L), .2, log = TRUE))
        }
        expect_equal(unname(tinyAM:::.rec_nll(log(report$R), states$log_mu_R, p, d)), unname(density))
        expect_equal(states$log_N, log(report$N))
        expect_equal(states$W * states$P * report$N, report$S)
        expect_equal(simulated$log_r_init, p$log_r_init)
      }
    }
  }
})

test_that("zero-lag models reject circular SSB and unavailable parent data", {
  expect_error(make_test_dat(R_settings = list(process = "iid", mu_form = ~ bh(ssb, lag = 0))), "circular")
  expect_error(make_test_dat(R_settings = list(process = "rw", mu_form = ~ bh(ssb))), "not RW")
  expect_error(make_test_dat(R_settings = list(process = "iid", mu_form = ~ bh(ssb) + ricker(ssb))), "one stock-recruit")
  expect_error(make_test_dat(R_settings = list(process = "iid", mu_form = ~ bh(ssb, lag = -1))), "non-negative")
  expect_error(make_test_dat(R_settings = list(process = "iid", mu_form = ~ bh(ssb, lag = 1e12))), "non-negative")
  expect_error(make_test_dat(
    years = 1983:1986,
    R_settings = list(process = "iid", mu_form = ~ bh(ssb))
  ), "saturated")
  expect_error(make_test_dat(
    years = 1983:1985,
    R_settings = list(process = "iid", mu_form = ~ bh(ssb), sd = .3)
  ), "saturated")
  expect_error(make_test_dat(years = 1983:1985, R_settings = list(process = "iid", mu_form = ~ bh(ssb, lag = 3))), "No historical")
  obs <- cod_obs
  obs$maturity$obs[obs$maturity$age == 2] <- 0
  d <- make_test_dat(
    data = obs, years = 1983:1995, ages = 2:8,
    N_settings = list(process = "off"), R_settings = list(process = "iid", mu_form = ~ bh(ssb, lag = 0))
  )
  p <- make_par(d)
  expect_true(is.finite(nll_fun(p, d)))
  set.seed(94)
  expect_true(all(is.finite(nll_fun(p, d, simulate = TRUE)$log_r)))
})

test_that("recruitment reports exclude boundaries and keep uncertainty scales", {
  d <- make_test_dat(
    years = 1983:1995, ages = 2:8,
    N_settings = list(process = "off"), R_settings = list(process = "iid", mu_form = ~ bh(ssb))
  )
  p <- make_par(d)
  obj <- RTMB::MakeADFun(function(p) nll_fun(p, d), p, silent = TRUE)
  fit <- list(
    dat = d, obj = obj, rep = obj$report(), sdrep = NULL,
    parameter_values = obj$env$last.par
  )
  class(fit) <- c("tam_fit", "list")
  tab <- tidy_recruitment(fit)
  expect_equal(tab$pairs$year, 1985:1995)
  expect_equal(tab$pairs$parent_year, 1983:1993)
  expect_true(all(is.na(tab$residual$se)))
  expect_true(all(tab$residual$se_scale == "reported"))
  expect_true(all(tab$curve$se_scale == "log"))
  expect_true(all(is.na(tab$curve$se)))
  expect_equal(nrow(tab$reference), 0L)
  expect_false(any(grepl("^rec_", names(tidy_sdrep(fit)))))
  fit$rep$rec_log_parent[2L] <- NaN
  invalid <- tidy_recruitment(fit)
  expect_null(invalid$curve)
  expect_null(invalid$reference)
  expect_true(is.nan(invalid$pairs$ssb[2L]))
  expect_equal(invalid$pairs$parent_year, tab$pairs$parent_year)
  expect_equal(invalid$pairs$recruitment, tab$pairs$recruitment)
  expect_identical(invalid$prediction, tab$prediction)
  obs <- cod_obs
  obs$pop_covariates$constant <- 1
  expect_error(prepare_tam(obs,
    years = 1983:1995, ages = 2:8,
    R_settings = list(process = "iid", mu_form = ~ bh(ssb) + constant)
  ), "productivity")
})

test_that("estimated recruitment AR1 links remain differentiable", {
  d <- make_test_dat(
    years = 1983:1995, ages = 2:8,
    N_settings = list(process = "off"), R_settings = list(process = "ar1", mu_form = ~ bh(ssb))
  )
  p <- make_par(d)
  obj <- RTMB::MakeADFun(function(p) nll_fun(p, d), p, silent = TRUE)
  expect_true(all(is.finite(obj$gr(obj$par))))
})

test_that("curve parameters without intervals still plot and boundary years align", {
  d <- data.frame(
    par = c("sr_alpha", "sr_beta"), coef = NA_character_,
    est = c(2, .001), lwr = NA_real_, upr = NA_real_
  )
  expect_s3_class(plotly::plotly_build(plot_par(d)), "plotly")
  older <- make_test_dat(R_settings = list(process = "iid", mu_form = ~ bh(ssb, lag = 4)))
  younger <- make_test_dat(R_settings = list(process = "iid", mu_form = ~ bh(ssb, lag = 2)))
  p <- make_par(older)
  p$log_r_init[] <- c(1, 2, 3)
  merged <- tinyAM:::.merge_start_par(make_par(younger), p)
  expect_equal(unname(merged$log_r[c("1985", "1986")]), c(2, 3))
})

test_that("stock-recruit support warnings remain advisory", {
  d <- make_test_dat(R_settings = list(process = "ar1", mu_form = ~ ricker(ssb)))
  fit <- list(
    dat = d, rep = list(rec_log_parent = log(seq(100, 120, length.out = length(d$rec$eligible)))),
    sdrep = list(
      pdHess = TRUE, par.fixed = c(log_sr_alpha = 0, log_sr_beta = 0, logit_phi_r = 0),
      cov.fixed = diag(c(4, 4, 1))
    )
  )
  issues <- tinyAM:::.rec_fit_advisories(fit)$issue
  expect_true(all(c("stock_recruit_support", "stock_recruit_uncertainty", "recruitment_AR1_uncertainty") %in% issues))
})

test_that("stock-recruit innovation advisories use historical process years", {
  for (process in c("iid", "ar1")) {
    d <- make_test_dat(
      years = 1983:2005, ages = 2:8,
      N_settings = list(process = "off"), R_settings = list(process = process, mu_form = ~ bh(ssb)),
      proj_settings = list(n_proj = 3, n_mean = 2, F_mult = 1)
    )
    n <- length(d$rec$eligible)
    fit <- list(dat = d, rep = list(
      rec_log_parent = log(seq(100, 1000, length.out = n)),
      rec_innovation = seq_len(n)
    ), sdrep = NULL)
    expect_true("recruitment_innovation_correlation" %in% tinyAM:::.rec_fit_advisories(fit)$issue)
    withr::local_seed(918)
    e <- rnorm(n)
    e[d$is_proj[d$rec$eligible]] <- 1e8
    if (process == "ar1") e[1L] <- 1e8
    fit$rep$rec_innovation <- e
    expect_false("recruitment_innovation_correlation" %in% tinyAM:::.rec_fit_advisories(fit)$issue)
    fit$rep$rec_innovation[] <- 0
    expect_false("recruitment_innovation_correlation" %in% tinyAM:::.rec_fit_advisories(fit)$issue)
    fit$rep$rec_innovation <- c(seq_len(14), rep(NA_real_, n - 14L))
    expect_false("recruitment_innovation_correlation" %in% tinyAM:::.rec_fit_advisories(fit)$issue)
  }
})

test_that("initial recruitment deviations are zero under a stock-recruit curve", {
  for (curve in c("bh", "ricker")) {
    for (process in c("iid", "ar1")) {
      d <- make_test_dat(
        years = 1983:1995, ages = 2:8, N_settings = list(process = "off"),
        R_settings = list(process = process, mu_form = as.formula(paste0("~ ", curve, "(ssb)")))
      )
      p <- make_par(d)
      report <- RTMB::MakeADFun(function(p) nll_fun(p, d), p, silent = TRUE)$report()
      expect_equal(unname(report$rec_residual), rep(0, length(d$rec$eligible)), tolerance = 1e-12)
      expect_equal(unname(report$rec_log_mean[1L]), p$log_r0)
    }
  }
})

test_that("recruitment projections hold only referenced annual covariates", {
  obs <- cod_obs
  obs$pop_covariates$temp <- ifelse(obs$pop_covariates$age == 2, sin(obs$pop_covariates$year), NA)
  obs$pop_covariates$unused <- NA_real_
  expect_message(d <- make_test_dat(
    data = obs, years = 1983:1995, ages = 2:8,
    N_settings = list(process = "off"), R_settings = list(process = "ar1", mu_form = ~temp, sd = .2, phi = .5),
    proj_settings = list(n_proj = 2, n_mean = 2, F_mult = 1)
  ), "terminal covariate values: temp")
  expect_equal(tail(d$rec$data$temp, 3), rep(sin(1995), 3))
  p <- make_par(d)
  p$rec_beta[] <- c(2, .3)
  p$log_r[] <- tinyAM:::.rec_mean(p, d)[d$rec$eligible]
  p$log_r["1995"] <- p$log_r["1995"] + 1
  # The joint process mode decays terminal residuals by phi in forecasts.
  p$log_r[c("1996", "1997")] <- tail(tinyAM:::.rec_mean(p, d), 2) + c(.5, .25)
  states <- tinyAM:::.population_states(p, d, matrix(.3, length(d$years), length(d$ages)))
  expect_equal(unname(tail(states$eta_R, 2)), c(0, 0), tolerance = 1e-12)
  expect_error(make_test_dat(R_settings = list(process = "iid", mu_form = ~ iid(year, by = age))), "residual process terms")
  expect_error(make_test_dat(R_settings = list(process = "iid", mu_form = ~ bh(ssb) + logistic(age))), "Unsupported")
})

test_that("recruitment age and N0 choices preserve boundary semantics", {
  obs <- cod_obs
  for (name in names(obs)) obs[[name]]$age <- obs[[name]]$age - 2L
  obs$maturity$obs[obs$maturity$age == 0] <- 0
  d <- make_test_dat(
    data = obs, years = 1983:1995, ages = 0:6,
    N_settings = list(process = "off"), R_settings = list(process = "iid", mu_form = ~ bh(ssb))
  )
  expect_equal(d$rec$curve$lag, 0L)
  expect_equal(d$rec$boundary, 1L)
  p <- make_par(d)
  report <- RTMB::MakeADFun(function(p) nll_fun(p, d), p, silent = TRUE)$report()
  expect_equal(unname(report$rec_log_parent), unname(log(report$S_total[-1L])))
  for (init in c("exp", "free", "latent", "mono", "capped")) {
    d <- make_test_dat(
      years = 1983:1995, ages = 2:14,
      N_settings = list(process = "iid", init = init), R_settings = list(process = "iid", mu_form = ~ ricker(ssb, lag = 4))
    )
    p <- make_par(d)
    obj <- RTMB::MakeADFun(function(p) nll_fun(p, d), p, silent = TRUE)
    expect_true(is.finite(obj$fn()))
    expect_equal(names(p$log_r_init), as.character(1984:1986))
    expect_equal(names(p$log_r), as.character(1987:1995))
    expect_equal(unname(obj$report()$rec_residual), rep(0, 9L), tolerance = 1e-12)
  }
})

test_that("curve displays use median numeric covariates and declared factor levels", {
  obs <- cod_obs
  obs$pop_covariates$temp <- ifelse(obs$pop_covariates$age == 2, obs$pop_covariates$year - 1983, NA)
  obs$pop_covariates$phase <- factor(ifelse(obs$pop_covariates$year %% 2, "b", "a"), levels = c("b", "a"))
  d <- make_test_dat(
    data = obs, years = 1983:1995, ages = 2:8,
    N_settings = list(process = "off"), R_settings = list(process = "iid", mu_form = ~ bh(ssb) + temp + phase)
  )
  p <- make_par(d)
  p$rec_beta[] <- c(.1, .3)
  obj <- RTMB::MakeADFun(function(p) nll_fun(p, d), p, silent = TRUE)
  fit <- structure(list(
    dat = d, obj = obj, rep = obj$report(), sdrep = NULL,
    parameter_values = obj$env$last.par
  ), class = c("tam_fit", "list"))
  tab <- tidy_recruitment(fit)
  expect_equal(tab$reference$value, c("6", "b"))
  expect_equal(log(tab$curve$est), unname(tinyAM:::.rec_log_curve(log(tab$curve$ssb), p, d$rec$curve) + .6))
  withr::local_options(contrasts = c("contr.sum", "contr.poly"))
  expect_equal(tidy_recruitment(fit)$curve, tab$curve)
  obs$pop_covariates$temp <- 1
  expect_warning(d <- make_test_dat(data = obs, R_settings = list(process = "rw", mu_form = ~temp)), "cancel")
  expect_false("rec_beta" %in% names(make_par(d)))
})

test_that("recruitment curve displays retain fitted covariate bases", {
  obs <- cod_obs
  obs$pop_covariates$temp <- ifelse(obs$pop_covariates$age == 2, obs$pop_covariates$year - 1983, NA)
  for (term in c("poly(temp, 2)", "scale(temp)", "splines::ns(temp, df = 3)")) {
    spec <- list(process = "iid", mu_form = as.formula(paste("~ bh(ssb) +", term)))
    d <- make_test_dat(
      data = obs, years = 1983:1995, ages = 2:8,
      N_settings = list(process = "off"), R_settings = spec
    )
    p <- make_par(d)
    p$rec_beta[] <- seq_along(p$rec_beta) / 10
    obj <- RTMB::MakeADFun(function(p) nll_fun(p, d), p, silent = TRUE)
    fit <- structure(list(
      dat = d, obj = obj, rep = obj$report(), sdrep = NULL,
      parameter_values = obj$env$last.par
    ), class = c("tam_fit", "list"))
    tab <- tidy_recruitment(fit)
    offset <- drop(d$rec$matrix[d$rec$data$temp == 6, , drop = FALSE] %*% p$rec_beta)
    expect_equal(tab$reference$value, "6")
    expect_equal(
      log(tab$curve$est),
      unname(tinyAM:::.rec_log_curve(log(tab$curve$ssb), p, d$rec$curve) + offset)
    )
  }
})
