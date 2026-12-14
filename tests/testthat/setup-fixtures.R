## Common fixtures shared across testthat files

YEARS <- 1983:2024
AGES <- 2:14

if (!exists("cod_obs", inherits = TRUE)) {
  cod_obs <- tinyAM::cod_obs
}

make_test_dat <- function(...) {
  args <- list(data = cod_obs, years = YEARS, ages = AGES)
  supplied <- list(...)
  args[names(supplied)] <- supplied
  if (!"data" %in% names(supplied)) {
    # This fixture represents the chosen terminal age as one explanatory group,
    # retaining the former plus-age mean rather than choosing an older-age group.
    c <- args$data$catch
    c$F_a_block[c$age >= max(args$ages)] <- c$F_a_block[match(max(args$ages), c$age)]
    args$data$catch <- c
  }
  do.call(prepare_tam, args)
}

# Give the observation sampler its own stream, independent of earlier state draws.
# Return the standard normal errors in input order, including gaps.
local_observation_noise <- function(dat, seed = 625L, .env = parent.frame()) {
  draw <- tinyAM:::.draw_log_observations
  seeded <- function(expr) withr::with_seed(seed, expr, .rng_kind = "Mersenne-Twister")
  testthat::local_mocked_bindings(.draw_log_observations = function(...) seeded(draw(...)),
    .env = .env)
  z <- rep(NA_real_, length(dat$is_observed))
  z[dat$is_observed] <- seeded(rnorm(sum(dat$is_observed)))
  z
}

if (exists("cod_obs", inherits = TRUE)) {
  default_dat <- make_test_dat(
    N_settings = list(process = "iid", init = "exp"),
    F_settings = list(process = "rw", mu_form = NULL),
    M_settings = list(process = "off", mu_form = NULL, mu_supplied = ~ I(0.3))
  )
  default_par <- make_par(default_dat)
} else {
  default_dat <- NULL
  default_par <- NULL
}

# CI also exercises the original assessment dimensions and additional renders.
extended_tests <- identical(Sys.getenv("TINYAM_EXTENDED_TESTS"), "true")

# Fit each variant once, on first use, without changing the test's random stream.
fit_test_cod <- function(years, ages) {
  withr::with_seed(1, fit_tam(
    cod_obs, years = years, ages = ages,
    N_settings = list(process = "iid", init = "exp"),
    F_settings = list(process = "rw", mu_form = NULL),
    M_settings = list(process = "off", mu_supplied = ~ I(0.3)),
    silent = TRUE, grad_tol = 0.1
  ))
}

delayedAssign("default_fit", fit_test_cod(YEARS, AGES))
delayedAssign("evaluation_fit", if (extended_tests) default_fit else fit_test_cod(2005:2024, 2:9))
delayedAssign("N_dev", withr::with_seed(1, update(evaluation_fit,
  start_par = as.list(evaluation_fit$sdrep, "Estimate"),
  proj_settings = list(n_proj = 3, n_mean = 3, F_mult = 1)
)))
delayedAssign("M_dev", withr::with_seed(1, update(N_dev,
  N_settings = list(process = "off", init = "exp"),
  M_settings = list(process = "ar1", mu_supplied = ~ I(0.3),
                    age_breaks = c(3, max(N_dev$dat$ages)))
)))
delayedAssign("fits", list(N_dev = N_dev, M_dev = M_dev))

# The 2023 peel and its reference also exercise stacking and dashboard output.
delayedAssign("one_peel", fit_retro(evaluation_fit, folds = 1, progress = FALSE))

description_test_fit <- function(...) {
  settings <- list(
    years = 2003:2010, ages = 2:12,
    N_settings = list(process = "off", init = "exp"),
    R_settings = list(process = "off", mu_form = ~ factor(year)),
    F_settings = list(process = "off", mu_form = ~ factor(year) + factor(age)),
    M_settings = list(process = "off", mu_supplied = ~ I(0.42)),
    index_settings = list(q_form = ~ mono(q_block))
  )
  overrides <- list(...)
  settings[names(overrides)] <- overrides
  dat <- do.call(make_test_dat, settings)
  structure(list(dat = dat, call = quote(update(previous_fit))), class = "tam_fit")
}
