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

if (requireNamespace("RTMB", quietly = TRUE) && exists("cod_obs", inherits = TRUE)) {
  set.seed(1)
  default_fit <- fit_tam(
    cod_obs,
    years = YEARS,
    ages = AGES,
    N_settings = list(process = "iid", init = "exp"),
    F_settings = list(process = "rw", mu_form = NULL),
    M_settings = list(process = "off", mu_supplied = ~ I(0.3)),
    silent = TRUE,
    grad_tol = 0.1
  )

  set.seed(1)
  N_dev <- update(
    default_fit,
    start_par = as.list(default_fit$sdrep, "Estimate"),
    proj_settings = list(n_proj = 3, n_mean = 3, F_mult = 1),
    silent = TRUE
  )

  set.seed(1)
  M_dev <- update(
    N_dev,
    N_settings = list(process = "off", init = "exp"),
    M_settings = list(
      process = "ar1",
      mu_supplied = ~ I(0.3),
      age_breaks = c(3, 14)
    )
  )
  fits <- list(N_dev = N_dev, M_dev = M_dev)
} else {
  default_fit <- NULL
  N_dev <- NULL
  M_dev <- NULL
}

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
