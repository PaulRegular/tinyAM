core_report <- function(par, dat) {
  RTMB::MakeADFun(function(p) nll_fun(p, dat), par, silent = TRUE)$report()
}

test_that("M states start at their mean, including age blocks and delayed deviations", {
  for (process in c("iid", "ar1")) {
    dat <- make_test_dat(
      years = 2000:2005, ages = 2:6,
      M_settings = list(
        process = process, mu_form = ~ 0 + I(year - 2000),
        mu_supplied = ~ I(0.2 + 0.1 * (age >= 4)),
        age_breaks = c(2, 4, 6), first_dev_year = 2002
      )
    )
    par <- make_par(dat)
    rep <- core_report(par, dat)
    expect_equal(rep$M, rep$mu_M)
    expect_equal(
      unname(par$log_m),
      unname(log(rep$mu_M[rownames(par$log_m), dat$M_settings$age_block_start]))
    )
    expect_true(is.finite(nll_fun(par, dat)))

    par$mu_m[] <- 0.1
    rep <- core_report(par, dat)
    par$log_m[] <- log(rep$mu_M[rownames(par$log_m), dat$M_settings$age_block_start])
    expect_equal(core_report(par, dat)$M, rep$mu_M)
  }
})

test_that("simulated F and M states share the log-mean and zero-deviation convention", {
  for (process in c("iid", "ar1")) {
    dat <- make_test_dat(
      years = 2000:2005, ages = 2:6,
      F_settings = list(process = process, mu_form = ~ 1 + I(year - 2000)),
      M_settings = list(
        process = process, mu_form = ~ 0 + I(year - 2000),
        mu_supplied = ~ I(0.3), age_breaks = c(3, 6)
      )
    )
    par <- make_par(dat)
    par$log_mu_f[] <- c(log(0.4), 0.05)
    par$mu_m[] <- 0.1
    par$log_sd_f <- par$log_sd_m <- log(0.2)
    if (process == "ar1") {
      par$logit_phi_f[] <- par$logit_phi_m[] <- qlogis(0.3)
    }
    report <- core_report(par, dat)
    log_mu_F <- log(report$mu_F[!dat$is_proj, , drop = FALSE])
    log_mu_M <- log(report$mu_M[rownames(par$log_m),
      dat$M_settings$age_block_start,
      drop = FALSE
    ])
    set.seed(704)
    draws <- replicate(200, nll_fun(par, dat, simulate = TRUE), simplify = FALSE)
    mean_log_f <- Reduce(`+`, lapply(draws, `[[`, "log_f")) / length(draws)
    mean_log_m <- Reduce(`+`, lapply(draws, `[[`, "log_m")) / length(draws)
    expect_lt(max(abs(mean_log_f - log_mu_F)), 0.06)
    expect_lt(max(abs(mean_log_m - log_mu_M)), 0.06)
    eta_log_f <- vapply(draws, function(x) mean(x$log_f - log_mu_F), numeric(1))
    eta_log_m <- vapply(draws, function(x) mean(x$log_m - log_mu_M), numeric(1))
    expect_lt(abs(mean(eta_log_f)), 0.03)
    expect_lt(abs(mean(eta_log_m)), 0.03)
  }
})

test_that("simulation uses returned states, recursive cohorts and matching observation SDs", {
  simulate_process <- .rprocess_scaled
  testthat::local_mocked_bindings(
    .rprocess_scaled = function(x, sd, process, ...) {
      if (process == "ar1") return(matrix(0.1, nrow(x), ncol(x)))
      simulate_process(x, sd, process, ...)
    },
    .package = "tinyAM"
  )

  for (n_process in c("off", "iid", "ar1")) {
    dat <- make_test_dat(
      years = 2000:2005, ages = 2:6,
      N_settings = list(process = n_process, init = "exp"),
      F_settings = list(process = "iid", mu_form = ~1),
      M_settings = list(process = "iid", mu_supplied = ~ I(0.3)),
      proj_settings = list(n_proj = 2, n_mean = 1, F_mult = c(0.8, 1.2))
    )
    # Missing rows precede observed rows; every row has a distinct SD.
    dat$log_sd_catch_supplied <- log(seq_len(nrow(dat$obs$catch)) / 100)
    dat$log_sd_index_supplied <- log(seq_len(nrow(dat$obs$index)) / 50)
    par <- make_par(dat)
    par$log_sd_r <- log(0.2)
    par$log_sd_f <- par$log_sd_m <- log(0.1)
    if (n_process != "off") par$log_sd_n <- log(0.1)
    before <- core_report(par, dat)
    sims <- withr::with_seed(704, nll_fun(par, dat, simulate = TRUE))
    par[intersect(names(par), names(sims))] <- sims[intersect(names(par), names(sims))]
    rep <- core_report(par, dat)
    # Replay the standard normal draws in process order, with fixed AR1 departures.
    withr::local_seed(704)
    expect_equal(as.vector(sims$log_f), rnorm(length(par$log_f), sd = .1))
    expect_equal(as.vector(sims$log_m), rnorm(length(par$log_m), log(.3), .1))
    eta_n <- matrix(switch(n_process, off = 0, iid = rnorm(length(par$log_n), sd = .1),
                           ar1 = .1), nrow(rep$N) - 1L, ncol(rep$N) - 1L)
    expect_equal(as.numeric(diff(c(par$log_r0, sims$log_r))), rnorm(length(par$log_r), sd = .2))
    expect_false(isTRUE(all.equal(rep$log_pred, before$log_pred)))
    keep <- dat$is_observed
    expect_equal(sims$log_obs[keep], rnorm(sum(keep), rep$log_pred[keep], rep$sd_obs[keep]))
    expect_true(all(is.na(sims$log_obs[dat$is_missing])))
    for (y in 2:nrow(rep$N)) {
      survivors <- rep$N[y - 1, ] * exp(-rep$Z[y - 1, ])
      expected <- survivors[-length(survivors)]
      expected[length(expected)] <- expected[length(expected)] + tail(survivors, 1)
      expected <- expected * exp(eta_n[y - 1L, ])
      expect_equal(unname(rep$N[y, -1]), unname(expected))
    }
  }
})

test_that("IID and AR1 M models fit with absolute mortality states", {
  base <- evaluation_fit
  for (process in c("iid", "ar1")) {
    fit <- update(base,
      N_settings = list(process = "off", init = "exp"),
      M_settings = list(process = process, mu_supplied = ~ I(0.3),
                        age_breaks = c(3, max(base$dat$ages))),
      silent = TRUE
    )
    expect_true(is.finite(fit$opt$objective))
    expect_true(fit$is_converged)
    par <- as.list(fit$sdrep, "Estimate")
    expect_equal(
      unname(fit$rep$M[rownames(par$log_m), "3"]),
      unname(exp(par$log_m[, 1]))
    )
  }
})

test_that("generative predictions remain finite when abundance underflows", {
  dat <- make_test_dat(
    years = 2000:2005, ages = 2:6,
    N_settings = list(process = "off", init = "exp"),
    F_settings = list(process = "iid", mu_form = ~1)
  )
  par <- make_par(dat)
  par$log_mu_f[] <- log(2000)
  par$log_sd_f <- log(0.01)
  set.seed(510)
  sims <- nll_fun(par, dat, simulate = TRUE)
  expect_true(all(is.finite(sims$log_obs[dat$is_observed])))
  expect_true(all(is.na(sims$log_obs[dat$is_missing])))
  par[intersect(names(par), names(sims))] <- sims[intersect(names(par), names(sims))]
  report <- core_report(par, dat)
  expect_true(any(report$N == 0))
  expect_true(all(is.finite(report$log_pred)))
})

test_that("retros and every hindcast fold use observed terminal years", {
  fit <- update(evaluation_fit,
    proj_settings = list(n_proj = 3, n_mean = 3, F_mult = c(0.5, 0.7, 0.9)),
    silent = TRUE
  )
  original <- fit
  original_par <- fit$obj$env$last.par.best
  terminal <- max(fit$dat$years[!fit$dat$is_proj])
  retro <- fit_retro(fit, folds = 1, progress = FALSE, start_from_fit = TRUE)
  expect_true(all(retro$fold_diagnostics$is_converged))
  expect_equal(as.integer(names(retro$fits[[1]])), (terminal - 1):terminal)
  expect_equal(
    vapply(retro$fits[[1]], tinyAM:::.terminal_year, numeric(1)),
    setNames(as.numeric((terminal - 1):terminal), names(retro$fits[[1]]))
  )
  hindcast <- fit_hindcast(fit, folds = 1, proj_settings = list(F_mult = 1),
    progress = FALSE, start_from_fit = TRUE)
  expect_true(all(hindcast$fold_diagnostics$is_converged))
  expect_equal(names(hindcast$fits[[1]]), names(retro$fits[[1]]))
  for (nm in names(hindcast$fits[[1]])) {
    fold <- hindcast$fits[[1]][[nm]]
    if (as.numeric(nm) == terminal) {
      expect_false(any(fold$dat$is_proj))
      expect_equal(fold$dat$proj_settings$n_proj, 0)
      next
    }
    expect_equal(sum(fold$dat$is_proj), 1)
    expect_equal(max(fold$dat$years), as.numeric(nm) + 1)
    expect_equal(fold$dat$proj_settings$n_mean, 1)
    expect_equal(unname(fold$dat$proj_settings$F_mult), 1)
    expect_equal(
      unname(fold$rep$F[fold$dat$is_proj, ]),
      unname(fold$rep$F[as.character(nm), ])
    )
  }
  expect_identical(fit, original)
  expect_identical(fit$obj$env$last.par.best, original_par)
})

test_that("sim_tam keeps observations consistent with redrawn and retained states", {
  fit <- default_fit
  par <- as.list(default_fit$sdrep, "Estimate")
  par$log_sd_f <- par$log_sd_n <- par$log_sd_r <- log(0.1)
  par$log_sd_catch[] <- log(1e-8)
  par$log_sd_index[] <- log(1e-8)
  for (redraw in c(FALSE, TRUE)) {
    set.seed(62)
    sim <- tinyAM:::.sim_obs(fit, function(fit) par, redraw_random = redraw)
    catch <- merge(sim$catch, sim$N[, c("year", "age", "est")], by = c("year", "age"))
    names(catch)[names(catch) == "est"] <- "N"
    catch <- merge(catch, sim$F[, c("year", "age", "est")], by = c("year", "age"))
    names(catch)[names(catch) == "est"] <- "F"
    catch <- merge(catch, sim$Z[, c("year", "age", "est")], by = c("year", "age"))
    expected <- with(catch, log(N * F / est * (1 - exp(-est))))
    observed <- !is.na(catch$obs)
    expect_equal(log(catch$obs[observed]), expected[observed], tolerance = 1e-6)
    expect_true(all(is.finite(expected)))
  }
})
