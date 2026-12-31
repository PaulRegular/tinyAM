population_smooth_args <- function(years = 1983:1991) {
  data <- cod_obs
  data$pop_covariates$temperature <- sin((data$pop_covariates$year - 1983) / 2)
  list(data = data, years = years, ages = 2:8,
    N_settings = list(process = "off", mu_form = ~s(temperature, k = 4)),
    R_settings = list(process = "off", mu_form = ~s(temperature, k = 4)),
    F_settings = list(process = "off", mu_form = ~1),
    M_settings = list(process = "off", mu_supplied = ~I(.3),
      mu_form = ~0 + s(temperature, k = 4)),
    index_settings = list(q_form = ~1))
}

test_that("population smooths change their own process means and add one Gaussian penalty each", {
  dat <- do.call(prepare_tam, population_smooth_args())
  par <- make_par(dat)
  terms <- list(N = dat$N_terms[[1L]], M = dat$M_terms[[1L]], R = dat$R_terms[[1L]])
  coefficient <- c(N = "mu_n", M = "mu_m", R = "rec_beta")
  expect_setequal(.formula_random_parameters(dat), vapply(terms, `[[`, "", "parameter"))

  shift <- list()
  for (component in names(terms)) {
    term <- terms[[component]]
    par[[term$parameter]][] <- seq_along(par[[term$parameter]]) / 10
    par[[term$sd_parameter]][] <- log(.25)
    par[[coefficient[[component]]]][colnames(term$smooth_fixed)] <- -.2
    shift[[component]] <- drop(term$design %*% par[[term$parameter]]) -
      .2 * rowSums(term$smooth_fixed)
  }
  obj <- RTMB::MakeADFun(function(p) nll_fun(p, dat), par, silent = TRUE)
  report <- obj$report()
  for (component in names(terms)) {
    expect_equal(as.numeric(report[[paste0("eta_mu_", component, "_smooth")]]),
      shift[[component]], tolerance = 1e-10)
  }

  # Recruitment and first-year older abundance have separate boundary states.
  # On destination cells, the cohort smooth multiplies expected survivors.
  T <- length(dat$years)
  A <- length(dat$ages)
  cohort_shift <- matrix(shift$N, T, A)
  expect_true(all(cohort_shift[1L, ] == 0))
  expect_true(all(cohort_shift[, 1L] == 0))
  survivors <- report$N[-T, , drop = FALSE] * exp(-report$Z[-T, , drop = FALSE])
  destination <- survivors[, -A, drop = FALSE]
  destination[, A - 1L] <- destination[, A - 1L] + survivors[, A]
  expect_equal(unname(report$N[-1L, -1L]),
    unname(destination * exp(cohort_shift[-1L, -1L])), tolerance = 1e-10)
  expect_equal(as.numeric(log(report$M / .3)), shift$M, tolerance = 1e-10)
  eligible <- dat$rec$eligible
  expect_equal(as.numeric(log(report$R[eligible])),
    unname(par$rec_beta[["(Intercept)"]] + shift$R[eligible]), tolerance = 1e-10)

  # Holding coefficients fixed, the smoothing SD affects only the penalty.
  theta <- obj$par
  gradient <- obj$gr(theta)
  expect_true(all(is.finite(gradient)))
  for (term in terms) {
    index <- which(names(theta) == term$sd_parameter)
    expect_length(index, 1L)
    changed <- theta
    changed[index] <- log(.6)
    u <- par[[term$parameter]]
    expect_equal(obj$fn(changed) - obj$fn(theta),
      sum(dnorm(u, sd = .25, log = TRUE) - dnorm(u, sd = .6, log = TRUE)),
      tolerance = 1e-9)
    expect_equal(unname(gradient[index]), length(u) - sum((u / .25)^2),
      tolerance = 1e-9)
  }
})

test_that("population smooths train on eligible history and hold each fold's terminal covariate", {
  args <- population_smooth_args()
  past <- args$data$pop_covariates
  past$destination_temp <- replace(past$temperature, past$age == 2L | past$year == 1983L, NA)
  past$recruit_temp <- replace(past$temperature, past$age > 2L | past$year < 1986L, NA)
  past$temperature[past$year == 1991L] <- 25
  args$data$pop_covariates <- past
  args$N_settings$mu_form <- ~s(destination_temp, k = 4)
  args$R_settings$mu_form <- ~bh(S_total, lag = 3) + s(recruit_temp, k = 4)
  full <- do.call(prepare_tam, args)
  args$years <- 1983:1990
  args$proj_settings <- list(n_proj = 1L, F_mult = 1)
  fold <- suppressMessages(do.call(prepare_tam, args))

  for (component in c("N", "M", "R")) {
    name <- paste0(component, "_terms")
    term <- fold[[name]][[1L]]
    row_year <- if (component == "R") fold$years else fold$pop_data$year
    expect_equal(unname(term$design[row_year == 1991L, , drop = FALSE]),
      unname(term$design[row_year == 1990L, , drop = FALSE]))
    expect_equal(unname(term$smooth_fixed[row_year == 1991L, , drop = FALSE]),
      unname(term$smooth_fixed[row_year == 1990L, , drop = FALSE]))
    expect_false(identical(term$basis_signature$grid, full[[name]][[1L]]$basis_signature$grid))
  }
  expect_true(all(fold$R_terms[[1L]]$design[fold$rec$boundary, ] == 0))
  expect_false("(Intercept)" %in% colnames(fold$rec$matrix))

  par <- make_par(fold)
  term <- fold$R_terms[[1L]]
  par[[term$parameter]][] <- seq_along(par[[term$parameter]]) / 6
  obj <- RTMB::MakeADFun(function(p) nll_fun(p, fold), par, silent = TRUE)
  report <- obj$report()
  eligible <- fold$rec$eligible
  parents <- report$S_total[eligible - 3L]
  stock_recruit <- par$log_sr_alpha + log(parents) - log1p(exp(par$log_sr_beta) * parents)
  expect_equal(as.numeric(log(report$R[eligible])),
    as.numeric(stock_recruit + drop(fold$rec$matrix %*% par$rec_beta)[eligible] +
      (term$design %*% par[[term$parameter]])[eligible]), tolerance = 1e-9)
  fit <- structure(list(dat = fold, obj = obj, rep = report,
    parameter_values = obj$env$last.par), class = "tam_fit")
  recruitment <- tidy_recruitment(fit)
  expect_equal(recruitment$reference$covariate, "s(recruit_temp)")
  expect_match(recruitment$reference$value, "centered log recruitment contribution")
  curve <- recruitment$curve
  expect_equal(log(curve$est),
    as.numeric(.rec_log_curve(log(curve$ssb), par, list(type = "bh", variant = "standard"))), tolerance = 1e-9)
  expect_equal(recruitment$pairs$mean, as.numeric(report$R[eligible]), tolerance = 1e-9)
})

test_that("population simulation applies one smooth realization per component", {
  args <- population_smooth_args()
  args$N_settings$process <- "iid"
  args$R_settings$process <- "ar1"
  args$R_settings$sd <- .3
  args$R_settings$phi <- .35
  args$M_settings$process <- "iid"
  args$M_settings$age_breaks <- c(2, 9)
  dat <- do.call(prepare_tam, args)
  par <- make_par(dat)
  set.seed(184)
  simulated <- nll_fun(par, dat, simulate = TRUE)
  parameter_names <- .formula_random_parameters(dat)
  expect_true(all(parameter_names %in% names(simulated)))
  expect_true(all(vapply(simulated[parameter_names], function(x) any(x != 0), logical(1))))
  expect_equal(ncol(simulated$log_m), 1L)

  replay <- function(parameters) {
    use <- intersect(names(par), names(parameters))
    par[use] <- parameters[use]
    RTMB::MakeADFun(function(p) nll_fun(p, dat), par, silent = TRUE)$report()
  }
  report <- replay(simulated)
  expect_equal(unname(report$M[, 1L]), unname(report$M[, ncol(report$M)]))
  for (component in c("N", "M", "R")) {
    term <- dat[[paste0(component, "_terms")]][[1L]]
    expect_equal(as.numeric(report[[paste0("eta_mu_", component, "_smooth")]]),
      as.numeric(term$design %*% simulated[[term$parameter]]), tolerance = 1e-10)
  }
})

test_that("population smooths reject unsupported roles and latent predictors", {
  args <- population_smooth_args()
  bad <- args
  bad$N_settings$process <- "rw"
  expect_error(do.call(prepare_tam, bad), "smooths require process")
  bad <- args
  bad$R_settings$mu_form <- ~t2(age, year, k = c(4, 4))
  expect_error(do.call(prepare_tam, bad), "t2\\(\\)|univariate")
  bad <- args
  bad$M_settings$mu_form <- ~s(temperature, k = 4, by = age)
  expect_error(do.call(prepare_tam, bad), "by")
  bad <- args
  bad$data$pop_covariates$temperature[bad$data$pop_covariates$year == 1986L] <- NA_real_
  expect_error(do.call(prepare_tam, bad), "finite|missing")
  bad <- args
  bad$M_settings$process <- "iid"
  bad$M_settings$age_breaks <- c(2, 9)
  bad$data$pop_covariates$age_temperature <- with(bad$data$pop_covariates,
    temperature + pmin(age, 8L) / 15)
  bad$M_settings$mu_form <- ~0 + s(age_temperature, k = 4)
  expect_error(make_par(do.call(prepare_tam, bad)), "varies within M age_blocks")

  args$data$pop_covariates$prey <- exp(args$data$pop_covariates$temperature)
  args$data$pop_covariates$prey_sd <- .1
  args$covariate_settings <- list(prey = list(process = "iid"))
  unrelated <- do.call(prepare_tam, args)
  args$M_settings$mu_form <- ~0 + s(temperature, k = 4) + prey
  linked <- do.call(prepare_tam, args)
  expect_identical(unrelated$covariates$prey, linked$covariates$prey)
  expect_length(unrelated$covariate_terms$M, 0L)
  expect_length(linked$covariate_terms$M, 1L)
  args$M_settings$mu_form <- ~0 + mgcv::s(prey, k = 4)
  expect_error(do.call(prepare_tam, args), "[Ll]atent")
})
