# Fit once, on demand, for tests of F curves and dashboard overlays.
delayedAssign("curve_fit", local({
  grid <- expand.grid(year = 2000:2019, age = 1:8)
  data <- list(
    catch = transform(grid, obs = 1, relative_sd = .08),
    index = transform(grid, obs = 1, survey = "survey", samp_time = .5, relative_sd = .08),
    weight = transform(grid, obs = .2 * age^1.5), maturity = transform(grid, obs = plogis(age - 4))
  )
  settings <- list(
    N_settings = list(process = "off"),
    F_settings = list(process = "iid", mu_form = ~ mono(age)),
    catch_settings = list(sd_form = ~ 0, sd_supplied = ~ relative_sd),
    index_settings = list(q_form = ~ 1, sd_form = ~ 0, sd_supplied = ~ relative_sd))
  d <- do.call(prepare_tam, c(list(data = data), settings))
  p <- make_par(d)
  p$log_r0 <- log(1e6)
  p$log_sd_r <- log(.2)
  p$log_sd_f <- log(.15)
  p$log_mu_f[] <- log(.1)
  p$dmu_f[] <- c(.6, .4, .2, 0, 0, 0, 0)
  p$log_q[] <- log(.7)
  sim <- withr::with_seed(552, nll_fun(p, d, simulate = TRUE))
  values <- split(exp(sim$log_obs), d$obs_map$type)
  data$catch$obs <- values$catch
  data$index$obs <- values$index
  do.call(fit_tam, c(list(
    data = data, silent = TRUE,
    start_par = list(log_r0 = log(8e5))
  ), settings))
}))
