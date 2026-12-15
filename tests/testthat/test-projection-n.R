test_that("projected cohort innovations preserve conditional means and densities", {
  catch <- c(100, 80, 60)
  for (process in c("iid", "rw", "ar1", "cor_iid", "cor_rw", "cor_ar1")) {
    dat <- make_test_dat(years = 2000:2005, ages = 2:5,
      N_settings = list(process = process, sd_form = ~ 0 + factor(age)),
      proj_settings = list(n_proj = 3, catch = catch))
    par <- make_par(dat)
    future <- which(dat$is_proj)
    older <- seq_along(dat$ages)[-1L]
    expect_equal(rownames(par$log_n), as.character(2001:2005))
    expect_equal(rownames(par$eta_n_proj), as.character(dat$years[future]))
    expect_equal(colnames(par$eta_n_proj), as.character(dat$ages[older]))
    par$log_r0 <- log(1e5)
    par$log_r[] <- par$log_r0
    par$log_n[] <- log(5e4)
    par$log_f[] <- log(.15)
    par$log_sd_r <- par$log_sd_f <- log(.025)
    sd <- c(.12, .17, .23)
    par$sd_beta_n[] <- log(sd)
    type <- sub("^cor_", "", process)
    if (type == "ar1") par$logit_phi_n[] <- qlogis(.65)
    if (process == "cor_rw") par$atanh_rho_n[] <- atanh(.4)
    if (process %in% c("cor_ar1", "cor_iid")) par$logit_rho_n[] <- qlogis(.4)
    par$eta_n_proj[] <- c(.1, -.07, .04, .13, .17, -.11, -.09, .12, .03)
    report <- function(parameters) {
      RTMB::MakeADFun(function(p) nll_fun(p, dat), parameters, silent = TRUE)$report()
    }
    r <- report(par)

    # Reconstruct the cohort expectation directly from the previous survivors.
    survivors <- (r$N * exp(-r$Z))[-nrow(r$N), , drop = FALSE]
    pred <- survivors[, older - 1L, drop = FALSE]
    pred[, ncol(pred)] <- pred[, ncol(pred)] + survivors[, ncol(survivors)]
    residual <- log(r$N[-1L, older, drop = FALSE]) - log(pred)
    persistence <- switch(type, iid = 0, rw = 1, ar1 = .65)
    observed_innovations <- residual[future - 1L, ] - persistence * residual[future - 2L, ]
    expect_equal(unname(observed_innovations), unname(par$eta_n_proj), tolerance = 1e-8)
    expect_equal(unname(r$total_yield_pred[future]), catch, tolerance = 1e-8)

    # All three correlated variants use the same annual covariance.
    rho <- if (startsWith(process, "cor_")) .4 else 0
    covariance <- outer(sd, sd) * stats::toeplitz(rho^(seq_along(sd) - 1L))
    innovation_cost <- sum(par$eta_n_proj * t(solve(covariance, t(par$eta_n_proj)))) / 2
    at_mode <- par
    at_mode$eta_n_proj[] <- 0
    nll <- nll_fun(par, dat)
    expect_equal(nll - nll_fun(at_mode, dat), innovation_cost, tolerance = 1e-8)

    # The old absolute-state parameterization has the same joint density here.
    legacy <- par
    legacy$log_n <- rbind(par$log_n, log(r$N[future, older, drop = FALSE]))
    legacy$eta_n_proj <- NULL
    expect_equal(nll_fun(legacy, dat), nll, tolerance = 1e-10)
    expect_equal(report(legacy)$log_pred, r$log_pred, tolerance = 1e-9)

    set.seed(806)
    simulated <- nll_fun(par, dat, simulate = TRUE)
    set.seed(806)
    absolute <- nll_fun(legacy, dat, simulate = TRUE)
    expect_equal(simulated$log_obs, absolute$log_obs, tolerance = 1e-9)
    state_names <- intersect(names(par), names(simulated))
    par[state_names] <- simulated[state_names]
    replay <- report(par)
    expect_equal(unname(log(replay$N[-1L, older, drop = FALSE])), unname(absolute$log_n),
      tolerance = 1e-9)
    expect_equal(unname(replay$total_yield_pred[future]), catch, tolerance = 1e-8)
  }
})

test_that("extending a catch projection preserves historical fits and first-year uncertainty", {
  skip_if(is.null(default_fit), "Fitted model fixture unavailable")
  catch <- c(100, 80, 60)
  fitted <- lapply(c(1L, 3L), function(h) {
    update(default_fit, proj_settings = list(n_proj = h, catch = catch[seq_len(h)]),
      start_par = default_fit, silent = TRUE)
  })
  for (fit in fitted) {
    expect_true(check_tam(fit)$is_converged)
    expect_equal(fit$opt$objective, default_fit$opt$objective, tolerance = 1e-7)
    expect_equal(fit$opt$par, default_fit$opt$par, tolerance = 1e-4)
    expect_equal(unname(fit$rep$N[!fit$dat$is_proj, ]), unname(default_fit$rep$N),
      tolerance = 1e-4)
    expect_equal(unname(fit$rep$total_yield_pred[fit$dat$is_proj]),
      catch[seq_len(sum(fit$dat$is_proj))], tolerance = 1e-8)
  }
  first_year <- lapply(fitted, function(fit) {
    reports <- as.list(fit$sdrep, "Estimate", report = TRUE)
    estimate <- reports$log_n_projection
    se <- as.list(fit$sdrep, "Std. Error", report = TRUE)$log_n_projection
    expect_equal(unname(estimate), unname(log(fit$rep$N[fit$dat$is_proj, -1L, drop = FALSE])),
      tolerance = 1e-8)
    expect_equal(as.numeric(reports$log_F_bar), as.numeric(log(fit$rep$F_bar)), tolerance = 1e-8)
    expect_true(all(is.finite(se) & se > 0))
    rbind(estimate = estimate[1L, ], se = se[1L, ])
  })
  expect_equal(first_year[[1L]], first_year[[2L]], tolerance = 1e-4)

  fit <- fitted[[2L]]
  tables <- tidy_tam(fit, process_residuals = FALSE)
  expect_setequal(tables$deviations$N$year, default_fit$dat$years[-1L])
  projected <- subset(tables$random_par$log_n, is_proj)
  cells <- cbind(as.character(projected$year), as.character(projected$age))
  expect_equal(nrow(projected), 3L * (length(fit$dat$ages) - 1L))
  expect_equal(projected$est, unname(fit$rep$N[cells]), tolerance = 1e-8)

  last_year <- max(default_fit$dat$years)
  expect_error(update(default_fit, proj_settings = list(n_proj = 2, catch = c(100, 1e16)),
    start_par = default_fit, silent = TRUE), paste0(last_year + 2L, ".*infeasible"))
})
