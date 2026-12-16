test_that("a fleet closure gives exact zeros only where fishing stops", {
  # Only Gillnet fishes age 2. Close it in year 11, reopen it alone in
  # year 12, then close all fleets. The mean F here is for age 2 only.
  x <- sim_cod_obs
  x$catch$obs[x$catch$fleet != "Gillnet" & x$catch$age == 2] <- 0
  blocks <- list(Gillnet = NULL, Longline = c(3, 5, 7), Trawl = c(3, 4, 7))
  mult <- list(Trawl = c(.6, 0, 0), Longline = c(1, 0, 0), Gillnet = c(0, 1, 0))
  fit <- fit_tam(x, years = 1:10, ages = 2:6, N_settings = list(process = "off"),
    F_settings = list(process = "off", mu_form = ~ 0 + fleet, age_breaks = blocks, mean_ages = 2),
    index_settings = list(q_form = ~ 0),
    catch_settings = list(family = delta_lognormal(y50 = 50), sd_form = ~ 0, sd_supplied = ~ I(.2)),
    proj_settings = list(n_proj = 3, F_mult = mult), silent = TRUE)
  expect_true(fit$is_converged)
  catch <- subset(fit$obs_pred$catch, is_proj)
  zero <- with(catch, year == 13 | (year == 11 & (fleet == "Gillnet" | age == 2)) |
    (year == 12 & fleet != "Gillnet"))
  expect_equal(catch$is_structural, zero)
  expect_equal(catch$pred == 0, zero)
  expect_equal(catch$p_zero == 1, zero)
  expect_true(all(is.na(catch$pred_positive_mean[zero])))
  expect_true(all(is.na(catch$quantile_res)))

  for (nm in c("F", "F_full", "F_bar", "F_fleet", "F_full_fleet")) {
    d <- fit$pop[[nm]]
    expect_equal(d$est, as.numeric(fit$rep[[nm]]), tolerance = 1e-8)
    expect_true(all(d[d$est == 0, c("se", "lwr", "upr")] == 0))
    expect_equal(d$se_scale == "reported", d$est == 0)
    expect_true(all(is.finite(d$se) & is.finite(d$upr)))
  }
  expect_equal(subset(fit$pop$F_bar, is_proj)$est == 0, c(TRUE, FALSE, TRUE))
  expect_equal(subset(fit$pop$F_full, is_proj)$est == 0, c(FALSE, FALSE, TRUE))
  expect_equal(fit$rep$selectivity["11", "2"], 0)

  # Switching to equivalent catch limits should recover the same rates.
  # Each simulation must solve for new rates to meet those limits.
  target <- apply(fit$rep$yield_pred_by_fleet[fit$dat$is_proj, , ], c(1, 3), sum)
  quota <- update(fit, proj_settings = list(catch = target))
  expect_true(quota$is_converged)
  expect_equal(quota$rep$F_fleet, fit$rep$F_fleet, tolerance = 1e-7)
  expect_equal(quota$obs_pred$catch$is_structural, fit$obs_pred$catch$is_structural)
  rates <- subset(quota$pop$F_full_fleet, is_proj)
  expect_true(all(rates$se[rates$est == 0] == 0))
  expect_true(all(is.finite(rates$se)) && all(rates$se[rates$est > 0] > 0))
  sim <- sim_tam(quota, n = 1, par_uncertainty = "joint", redraw_random = TRUE,
    seed = 31, progress = FALSE)
  expect_equal(subset(sim$catch_pred_by_fleet, is_proj)$est == 0, zero)
  expect_true(all(is.na(subset(sim$catch, is_proj)$obs)))
  catches <- with(subset(sim$yield_pred_by_fleet, is_proj), tapply(est, list(year, fleet), sum))
  expect_equal(catches, target, ignore_attr = TRUE, tolerance = 1e-7)

  # A closure must not excuse a non-finite prediction in an open fleet.
  row <- with(fit$dat$obs_map, which(type == "catch" & year == 11 & fleet == "Trawl" & age == 3))
  fit$rep$log_pred[row] <- -Inf
  checks <- check_tam(fit)$numerical
  expect_equal(checks$status[checks$check == "predictions"], "fail")
})
