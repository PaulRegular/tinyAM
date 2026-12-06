# A conditional mode at fixed outer values isolates criterion mathematics from
# optimizer performance. Integration tests below also use the fitted fixtures.
ic_test_fit <- function(..., map = list()) {
  args <- list(data = cod_obs, years = 1983:1992, ages = 2:5,
    N_settings = list(process = "off"),
    F_settings = list(process = "iid", mu_form = ~1))
  supplied <- list(...)
  args[names(supplied)] <- supplied
  d <- do.call(prepare_tam, args)
  p <- make_par(d)
  random <- c("log_f", "log_r", tinyAM:::.formula_random_parameters(d))
  random <- c(random, unname(vapply(d$covariates, `[[`, character(1), "state_par")))
  if (d$N_settings$init == "latent") random <- c(random, "log_n0")
  if (d$N_settings$process != "off") random <- c(random, "log_n")
  if (d$M_settings$process != "off") random <- c(random, "log_m")
  o <- RTMB::MakeADFun(function(p) nll_fun(p, d), p, random = random, map = map, silent = TRUE)
  value <- as.numeric(o$fn(o$par))
  structure(list(dat = d, obj = o, parameter_values = o$env$last.par,
    parameter_map = map, opt = list(par = o$par, objective = value),
    is_converged = FALSE), class = "tam_fit")
}

test_that("marginal likelihood and AIC use active outer parameters", {
  f <- ic_test_fit(map = list(log_mu_f = factor(NA)))
  ll <- suppressWarnings(logLik(f))
  expect_s3_class(ll, "logLik")
  expect_equal(as.numeric(ll), -f$opt$objective)
  expect_equal(attr(ll, "df"), length(f$opt$par))
  expect_equal(attr(ll, "nobs"), sum(f$dat$is_observed))
  expect_equal(suppressWarnings(AIC(f)), 2 * f$opt$objective + 2 * length(f$opt$par))
  expect_equal(suppressWarnings(AIC(f, k = 3)), 2 * f$opt$objective + 3 * length(f$opt$par))
  multiple <- suppressWarnings(AIC(f, f))
  expect_named(multiple, c("df", "AIC"))
  expect_equal(multiple$AIC, rep(suppressWarnings(AIC(f)), 2))
  expect_error(AIC(f, list()), "tam_fit")
  expect_error(AIC(f, k = NA_real_), "finite")
})

test_that("independent measured states add their Gaussian likelihood and shrinkage EDF", {
  data <- cod_obs
  years <- 1983:1992
  # Register a series independent of all fish observations.
  d <- data$pop_covariates
  d$temp <- sin(d$year)
  d$temp_sd <- .4
  data$pop_covariates <- d
  base <- ic_test_fit(data = data)
  latent <- ic_test_fit(data = data,
    covariate_settings = list(temp = list(process = "iid", sd = .6, mean = 0)))
  ll <- function(f) suppressWarnings(logLik(f))
  expect_equal(attr(ll(latent), "nobs") - attr(ll(base), "nobs"), length(years))
  expect_equal(as.numeric(ll(latent)) - as.numeric(ll(base)),
    sum(dnorm(sin(years), 0, sqrt(.6^2 + .4^2), log = TRUE)), tolerance = 1e-6)
  edf <- function(f) suppressWarnings(cAIC(f, details = TRUE))$EDF
  expect_equal(edf(latent) - edf(base), length(years) * .6^2 / (.4^2 + .6^2),
    tolerance = 1e-6)
  expect_error(suppressWarnings(AIC(base, latent)), "covariate")
  changed <- latent
  changed$dat$covariates$temp$obs_sd[3] <- .9
  expect_error(suppressWarnings(cAIC(latent, changed)), "covariate")
})

test_that("Laplace marginal likelihood agrees with an exact Gaussian integral", {
  y <- c(-.3, .2, .6, 1.4)
  z <- diag(2)[c(1, 1, 2, 2), ]
  obj <- RTMB::MakeADFun(function(p) {
    -sum(RTMB::dnorm(y, p$beta + z %*% p$b, .4, log = TRUE)) -
      sum(RTMB::dnorm(p$b, 0, .6, log = TRUE))
  }, list(beta = 0, b = c(0, 0)), random = "b", silent = TRUE)
  opt <- nlminb(obj$par, obj$fn, obj$gr)
  covariance <- .6^2 * tcrossprod(z) + diag(.4^2, 4)
  residual <- y - opt$par[1]
  expected <- -.5 * (length(y) * log(2 * pi) +
    as.numeric(determinant(covariance, logarithm = TRUE)$modulus) +
    drop(crossprod(residual, solve(covariance, residual))))
  fit <- ic_test_fit()
  fit$obj <- obj
  fit$opt <- opt
  expect_equal(as.numeric(suppressWarnings(logLik(fit))), expected, tolerance = 1e-8)
  expect_equal(suppressWarnings(AIC(fit)), -2 * expected + 2, tolerance = 1e-8)
})

test_that("comparison checks observations and units, allowing row reordering", {
  f <- ic_test_fit()
  changed <- f
  observed_row <- which(changed$dat$is_observed)[1]
  changed$dat$obs_values[observed_row] <- changed$dat$obs_values[observed_row] + 1
  expect_error(AIC(f, changed), "same included")
  expect_error(cAIC(f, changed), "same included")
  changed <- f
  changed$dat$obs_map$unit <- "different units"
  expect_error(cAIC(f, changed), "units")
  changed <- f
  rows <- rev(seq_len(nrow(f$dat$obs_map)))
  changed$dat$obs_map <- f$dat$obs_map[rows, ]
  changed$dat$is_observed <- f$dat$is_observed[rows]
  changed$dat$obs_values <- f$dat$obs_values[rows]
  expect_identical(tinyAM:::.aic_observations(f), tinyAM:::.aic_observations(changed))
})

test_that("delta and Tweedie criteria compare models on the same sampled zeros", {
  has_tweedie <- requireNamespace("tweedie", quietly = TRUE) &&
    package_version(getNamespaceVersion("tweedie")) >= "3.2.0"
  data <- cod_obs
  data$index <- data$index[data$index$age <= 5, ]
  data$index$obs[data$index$year == 1983 & data$index$age == 3] <- 0
  baseline <- ic_test_fit(data = data)
  poisson <- ic_test_fit(data = data,
    index_settings = list(family = delta_lognormal(type = "poisson-link", y50 = 1e3)))
  logit <- ic_test_fit(data = data,
    index_settings = list(family = delta_gamma(y50 = 1e3)))
  expect_equal(attr(suppressWarnings(logLik(poisson)), "nobs"), sum(poisson$dat$is_observed))
  expect_error(AIC(baseline, poisson), "same included catch and survey observations")
  expect_error(cAIC(baseline, poisson), "same included catch and survey observations")
  expect_true(all(is.finite(suppressWarnings(AIC(logit, poisson))$AIC)))
  expect_true(all(is.finite(suppressWarnings(cAIC(logit, poisson))$cAIC)))
  if (has_tweedie) {
    tw <- ic_test_fit(data = data,
      index_settings = list(family = tweedie(power = 1.5)))
    expect_true(all(is.finite(suppressWarnings(AIC(logit, poisson, tw))$AIC)))
    expect_true(all(is.finite(suppressWarnings(cAIC(logit, poisson, tw))$cAIC)))
  }
  changed <- poisson
  changed$dat$obs_values[poisson$dat$delta$zero[1]] <- 1
  expect_error(AIC(poisson, changed), "same included catch and survey observations")
  expect_error(cAIC(poisson, changed), "same included catch and survey observations")

  data$index$obs[data$index$obs == 0 & !is.na(data$index$obs)] <- NA_real_
  positive <- ic_test_fit(data = data)
  gamma <- ic_test_fit(data = data, index_settings = list(family = stats::Gamma(link = "log")))
  expect_true(all(is.finite(suppressWarnings(AIC(positive, gamma))$AIC)))
  expect_true(all(is.finite(suppressWarnings(cAIC(positive, gamma))$cAIC)))
  if (has_tweedie) {
    tw_positive <- ic_test_fit(data = data,
      index_settings = list(family = tweedie(power = 1.5)))
    expect_true(all(is.finite(suppressWarnings(AIC(positive, gamma, tw_positive))$AIC)))
    expect_true(all(is.finite(suppressWarnings(cAIC(positive, gamma, tw_positive))$cAIC)))
  }
})

test_that("conditional fixed EDF counts estimated family parameters by series", {
  has_tweedie <- requireNamespace("tweedie", quietly = TRUE) &&
    package_version(getNamespaceVersion("tweedie")) >= "3.2.0"
  data <- cod_obs
  index <- subset(data$index, age <= 5)
  index$obs[index$year == 1983 & index$age == 3] <- 0
  estimated_families <- list(A = delta_lognormal(), B = delta_gengamma(type = "poisson-link"))
  fixed_families <- list(A = delta_lognormal(y50 = 1e3),
    B = delta_gengamma(type = "poisson-link", y50 = 1e3, Q = 0))
  if (has_tweedie) {
    estimated_families$C <- tweedie()
    fixed_families$C <- tweedie(power = 1.5)
  }
  data$index <- do.call(rbind, lapply(names(estimated_families), function(series) {
    d <- index
    d$survey <- series
    d
  }))
  estimated <- ic_test_fit(data = data, index_settings = list(sd_form = ~0 + survey,
    family = estimated_families))
  fixed <- ic_test_fit(data = data, index_settings = list(sd_form = ~0 + survey,
    family = fixed_families))
  estimated_ic <- suppressWarnings(cAIC(estimated, details = TRUE))
  fixed_ic <- suppressWarnings(cAIC(fixed, details = TRUE))
  expect_equal(estimated_ic$edf_fixed - fixed_ic$edf_fixed, 3 + as.integer(has_tweedie))
  observation <- tinyAM:::.fitted_objective(estimated, "observation")
  expect_equal(estimated_ic$logLik, -as.numeric(observation$env$f(estimated$parameter_values)))
  expect_equal(estimated_ic$cAIC, -2 * estimated_ic$logLik + 2 * estimated_ic$EDF)
  expect_gt(estimated_ic$n_random, 0)
  cache <- withr::local_tempfile(fileext = ".rds")
  saveRDS(estimated, cache)
  cached <- readRDS(cache)
  cached_ic <- suppressWarnings(cAIC(cached, details = TRUE))
  rownames(cached_ic) <- rownames(estimated_ic)
  expect_equal(cached_ic, estimated_ic)
})

test_that("simulation preserves the distinction between sampled and structural zeros", {
  data <- cod_obs
  data$catch$obs[data$catch$age > 5] <- NA_real_
  data$catch$obs[data$catch$age == 2] <- 0
  data$catch$obs[data$catch$year == 1983 & data$catch$age == 3] <- NA_real_
  fit <- ic_test_fit(data = data, F_settings = list(process = "iid", mu_form = ~1,
    age_breaks = 3:6), catch_settings = list(family = delta_lognormal(type = "poisson-link", y50 = 1e3)))
  sims <- sim_tam(fit, n = 2L, par_uncertainty = "none", progress = FALSE, seed = 12)
  catch <- sims$catch
  missing <- catch$year == 1983 & catch$age == 3
  sampled <- catch$age > 2 & !missing
  expect_true(all(catch$obs[catch$age == 2] == 0))
  expect_identical(is.na(catch$obs), missing)
  expect_true(any(catch$obs[sampled] == 0))
  expect_true(any(catch$obs[sampled] > 0))
})

test_that("sparse trace agrees with independently calculated Gaussian EDF", {
  s <- c(.2, .4, .6, .8, 1)
  covariance <- outer(s, s) * .4^abs(outer(1:5, 1:5, "-"))
  prior <- solve(covariance)
  z <- rbind(diag(5), diag(5), diag(5))
  joint <- prior + crossprod(z) / .7^2
  expected <- diag(solve(joint, prior))
  actual <- tinyAM:::.aic_trace(Matrix::Matrix(joint, sparse = TRUE), Matrix::Matrix(prior, sparse = TRUE))
  expect_equal(actual, expected, tolerance = 1e-10)
  # Prior entries beyond the joint sparsity pattern must still be included.
  joint <- diag(3, 5)
  joint[row(joint) == col(joint) + 1L | col(joint) == row(joint) + 1L] <- -.4
  prior <- diag(1, 5)
  prior[1, 5] <- prior[5, 1] <- .3
  actual <- tinyAM:::.aic_trace(Matrix::Matrix(joint, sparse = TRUE), Matrix::Matrix(prior, sparse = TRUE))
  expect_equal(actual, diag(solve(joint, prior)), tolerance = 1e-10)
  expect_equal(sum(1 - actual), 5 - sum(diag(solve(joint, prior))))
  prior[1, ] <- prior[, 1] <- 0
  expect_true(all(is.finite(tinyAM:::.aic_trace(Matrix::Matrix(joint, sparse = TRUE), Matrix::Matrix(prior, sparse = TRUE)))))
  expect_error(suppressWarnings(tinyAM:::.aic_trace(Matrix::Matrix(matrix(1, 5, 5), sparse = TRUE), Matrix::Diagonal(5))), "positive definite")
  expect_error(suppressWarnings(tinyAM:::.aic_trace(Matrix::Diagonal(5, -1), Matrix::Diagonal(5))), "positive definite")
  expect_warning(tinyAM:::.aic_trace(Matrix::Diagonal(2, c(1, 1e-14)), Matrix::Diagonal(2)), "numerically sensitive")
})

test_that("likelihood components preserve values and derivatives", {
  f <- ic_test_fit()
  process <- tinyAM:::.fitted_objective(f, "process")
  observation <- tinyAM:::.fitted_objective(f, "observation")
  p <- f$parameter_values
  expect_equal(f$obj$env$f(p), process$env$f(p) + observation$env$f(p))
  expect_equal(f$obj$env$f(p, order = 1),
    process$env$f(p, order = 1) + observation$env$f(p, order = 1), tolerance = 1e-8)
  expect_true(all(is.finite(observation$env$f(p, order = 1))))
  # Fixed F-mean and recruitment-SD coefficients only enter the process density.
  expected <- sum(names(f$opt$par) %in% c("log_r0", "log_q", "log_sd_catch", "log_sd_index"))
  expect_equal(tinyAM:::.aic_conditional_count(f, process, f$obj$env$lrandom()), expected)
})

test_that("cAIC reports reconciled EDF without changing the fitted object", {
  f <- ic_test_fit(index_settings = list(q_form = ~ factor(age) + rw(year, sd = .1)))
  before <- list(f$parameter_values, f$obj$env$last.par, f$obj$env$last.par.best, f$opt, f$dat)
  table <- suppressWarnings(cAIC(f, details = TRUE))
  expect_true(all(is.finite(unlist(table))))
  expect_equal(table$delta, 0)
  expect_gt(table$edf_other, 0)
  expect_equal(table$edf_random, unname(rowSums(table[paste0("edf_", c("rec", "N", "F", "M", "other"))])))
  expect_equal(table$EDF, table$edf_fixed + table$edf_random)
  expect_equal(table$cAIC, -2 * table$logLik + 2 * table$EDF)
  expect_equal(suppressWarnings(cAIC(f)), table$cAIC)
  expect_identical(before, list(f$parameter_values, f$obj$env$last.par, f$obj$env$last.par.best, f$opt, f$dat))
  # A later objective evaluation must not replace the stored fitted mode.
  f$obj$fn(f$opt$par + .02)
  later <- f$obj$env$last.par
  expect_equal(suppressWarnings(cAIC(f)), table$cAIC)
  expect_identical(f$obj$env$last.par, later)
  multiple <- suppressWarnings(cAIC(f, f))
  expect_named(multiple, c("EDF", "cAIC", "delta"))
  expect_equal(multiple$delta, c(0, 0))
  expect_error(cAIC(f, details = NA), "TRUE or FALSE")
  alternative <- ic_test_fit(index_settings = list(q_form = ~1))
  ranked <- suppressWarnings(cAIC(f, alternative))
  expect_true(all(diff(ranked$cAIC) >= 0))
  expect_equal(ranked$delta, ranked$cAIC - min(ranked$cAIC))
})

test_that("criterion warnings distinguish intrinsic and anchored walks", {
  f <- ic_test_fit()
  f$is_converged <- TRUE
  expect_no_warning(logLik(f)) # Anchored recruitment RW is proper.
  f$dat$F_settings$process <- "rw"
  expect_warning(logLik(f), "improper")
  f$dat$F_settings$process <- "iid"
  f$dat$N_settings$init <- "latent"
  expect_warning(logLik(f), "improper")
  f$dat$N_settings$init <- "exp"
  f$dat$N_settings$process <- "iid"
  expect_warning(tinyAM:::.aic_warnings(f, conditional = TRUE), "nonlinear")
  f$dat$N_settings$process <- "off"
  f$dat$rec$curve <- list(type = "bh")
  expect_warning(tinyAM:::.aic_warnings(f, conditional = TRUE), "nonlinear")
  f$dat$rec$curve <- NULL
  f$dat$covariate_terms$M <- list(list(kind = "abundance"))
  expect_warning(tinyAM:::.aic_warnings(f, conditional = TRUE), "nonlinear")
  f$dat$covariate_terms$M <- NULL
  f$bounds <- list(lower = f$opt$par, upper = rep(Inf, length(f$opt$par)))
  expect_warning(logLik(f), "bound")
})

test_that("fitted N and M processes are included in conditional EDF", {
  expect_true(is.finite(suppressWarnings(AIC(default_fit))))
  n <- suppressWarnings(cAIC(default_fit, details = TRUE))
  m <- suppressWarnings(cAIC(M_dev, details = TRUE))
  expect_gt(n$edf_N, 0)
  expect_gt(m$edf_M, 0)
  expect_equal(n$n_fixed, length(default_fit$opt$par))
  expect_equal(m$n_random, sum(M_dev$obj$env$lrandom()))
})

test_that("latent initial abundance and fixed M outside process ages are counted", {
  f <- ic_test_fit(N_settings = list(process = "off", init = "latent"))
  table <- suppressWarnings(cAIC(f, details = TRUE))
  expect_gt(table$edf_other, 0)
  expect_equal(table$n_random, sum(f$obj$env$lrandom()))
  partial <- ic_test_fit(M_settings = list(process = "iid", mu_form = ~0 + factor(age),
    age_breaks = 3:5, first_dev_year = 1983))
  process <- tinyAM:::.fitted_objective(partial, "process")
  count <- tinyAM:::.aic_conditional_count(partial, process, partial$obj$env$lrandom())
  plain <- ic_test_fit()
  ordinary <- tinyAM:::.aic_conditional_count(plain, tinyAM:::.fitted_objective(plain, "process"), plain$obj$env$lrandom())
  expect_equal(count, ordinary + 1L) # M mean controls age 2, outside fitted blocks.
})

test_that("forecast-only states do not add artificial AIC or EDF", {
  historical <- ic_test_fit()
  projected <- ic_test_fit(proj_settings = list(n_proj = 3))
  expect_equal(suppressWarnings(AIC(projected)), suppressWarnings(AIC(historical)), tolerance = 1e-7)
  h <- suppressWarnings(cAIC(historical, details = TRUE))
  p <- suppressWarnings(cAIC(projected, details = TRUE))
  expect_gt(p$n_random, h$n_random)
  expect_equal(p$EDF, h$EDF, tolerance = 1e-7)
  expect_equal(p$cAIC, h$cAIC, tolerance = 1e-7)
})

test_that("fixed and shared maps change the appropriate counts", {
  f <- ic_test_fit()
  q <- length(f$obj$env$parList()$log_q)
  shared <- ic_test_fit(map = list(log_q = factor(rep(1, q))))
  a <- suppressWarnings(cAIC(f, details = TRUE))
  b <- suppressWarnings(cAIC(shared, details = TRUE))
  expect_equal(a$n_fixed - b$n_fixed, q - 1)
  expect_equal(a$edf_fixed - b$edf_fixed, q - 1)
  fixed <- ic_test_fit(map = list(log_mu_f = factor(NA)))
  c <- suppressWarnings(cAIC(fixed, details = TRUE))
  expect_equal(a$n_fixed - c$n_fixed, 1)
  expect_equal(a$edf_fixed, c$edf_fixed)
})
