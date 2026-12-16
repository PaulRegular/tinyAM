test_that("standardized innovations match every process likelihood and stationary start", {
  x <- matrix(sin(1:20), 5, 4, dimnames = list(2000:2004, 2:5))
  sd <- c(.2, .4, .3, .6)
  for (process in c("iid", "rw", "ar1", "cor_iid", "cor_rw", "cor_ar1")) {
    walk <- process %in% c("rw", "cor_rw")
    for (pair in list(c(0, .6), c(.4, 0), c(.4, .6))) {
      rho <- if (startsWith(process, "cor_")) pair[1] else 0
      phi <- if (walk) 1 else if (endsWith(process, "ar1")) pair[2] else 0
      density <- function(x) .dprocess_scaled(x, sd, process, phi, rho)
      z <- .standardized_innovations(x, sd, process, phi, rho)
      innovation <- if (walk) diff(x) else
        rbind(x[1L, ] * sqrt(1 - phi^2), x[-1L, ] - phi * x[-nrow(x), ])
      covariance <- outer(sd, sd) * toeplitz(rho^(0:3))
      expected <- t(forwardsolve(t(chol(covariance)), t(innovation)))
      expect_equal(unname(z), unname(expected), tolerance = 1e-10)
      expect_equal(sum(z^2) / 2, as.numeric(density(x * 0) - density(x)), tolerance = 1e-10)
      expect_equal(nrow(z), nrow(x) - walk)
    }
  }
  expect_equal(.standardized_innovations(x[, 1, drop = FALSE], .2, "ar1", .6)[1, 1], x[1, 1] * .8 / .2)
})

test_that("standardizing simulated processes recovers the original independent Normal draws", {
  sd <- c(.2, .5, .3)
  ny <- 8L
  na <- length(sd)
  for (process in c("iid", "rw", "ar1", "cor_iid", "cor_rw", "cor_ar1")) {
    walk <- endsWith(process, "rw")
    phi <- if (walk) 1 else if (endsWith(process, "ar1")) .7 else 0
    rho <- if (startsWith(process, "cor_")) .4 else 0
    x <- withr::with_seed(739, rprocess(ny, na, sd, phi, rho))
    # Walks draw increments year by year, starting from a fixed first row.
    if (walk) expect_identical(x[1, ], numeric(na))
    rows <- ny - walk
    expected <- withr::with_seed(739, matrix(rnorm(rows * na), rows, na, byrow = walk))
    z <- .standardized_innovations(x, sd, process, phi, rho)
    expect_equal(z, expected, tolerance = 1e-12, info = process)
  }
})

.diagnostic_fixture <- function(process = "cor_ar1", rec = "rw", start = 1986,
                                curve = FALSE, mapped = FALSE, age_sd = FALSE) {
  d <- prepare_tam(cod_obs, years = 1983:1991, ages = 2:5,
    N_settings = list(process = process, sd_form = if (age_sd) ~I(age >= 4) else ~1),
    R_settings = list(process = rec, mu_form = if (curve) ~bh(ssb, lag = 2) else if (rec == "rw") NULL else ~1),
    F_settings = list(process = process,
      mu_form = if (endsWith(process, "rw")) NULL else ~1, sd_form = if (age_sd) ~I(age >= 4) else ~1),
    M_settings = list(process = process, first_dev_year = start, age_breaks = c(2, 4, 5),
      sd_form = if (age_sd) ~I(age >= 4) else ~1),
    proj_settings = list(n_proj = 2))
  p <- make_par(d)
  p$log_f[] <- sin(seq_along(p$log_f)) / 4
  p$log_n[] <- p$log_n + cos(seq_along(p$log_n)) / 10
  p$log_m[] <- log(.2) + cos(seq_along(p$log_m)) / 4
  if (process == "cor_rw") {
    p$atanh_rho_n[] <- atanh(-.3)
    p$atanh_rho_f[] <- atanh(.4)
    p$atanh_rho_m[] <- atanh(.2)
  }
  if (age_sd) for (component in c("n", "f", "m")) p[[paste0("sd_beta_", component)]] <- c(log(.3), .7)
  map <- if (mapped) list(log_sd_n = factor(NA)) else list()
  obj <- RTMB::MakeADFun(function(p) nll_fun(p, d), p, map = map, silent = TRUE)
  mode <- obj$par
  Q <- Matrix::Diagonal(length(mode), x = 100)
  Q <- Matrix::forceSymmetric(methods::as(Q, "CsparseMatrix"))
  dimnames(Q) <- list(names(mode), names(mode))
  structure(list(dat = d, obj = obj, parameter_values = mode, parameter_map = map,
    rep = obj$report(mode), sdrep = list(jointPrecision = Q)), class = "tam_fit")
}

test_that("joint perturbations have analytic covariance and restore RNG", {
  Q <- Matrix::forceSymmetric(Matrix::Matrix(matrix(c(4, 1, 0, 1, 3, .8, 0, .8, 2), 3)))
  set.seed(792)
  before <- .Random.seed
  J <- matrix(c(1, 0, 2, -1, .5, 1), 2)
  draws <- vapply(1:4000, function(seed) as.numeric(J %*% .process_perturbation(Q, seed)), numeric(2))
  expect_identical(.Random.seed, before)
  expect_equal(stats::cov(t(draws)), as.matrix(J %*% solve(Q) %*% t(J)), tolerance = .045)
  expect_identical(.process_perturbation(Q, 123456), .process_perturbation(Q, 123456))
  rm(".Random.seed", envir = .GlobalEnv)
  .process_perturbation(Q, 2)
  expect_false(exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
})

test_that("AD joint propagation agrees with directional differences of shared predictions", {
  fit <- .diagnostic_fixture(curve = TRUE, rec = "ar1", age_sd = TRUE)
  Q <- fit$sdrep$jointPrecision * 1e10
  fit$sdrep$jointPrecision <- Q
  sampled <- .tidy_process_residuals(fit, 721L)
  expect_equal(sampled$status$status, "ok")
  delta <- .process_perturbation(Q, 721L)
  dat <- fit$dat; dat$.likelihood_component <- "process_innovations"
  g <- function(values) nll_fun(fit$obj$env$parList(par = values), dat)
  directional <- as.numeric((g(fit$parameter_values + delta) - g(fit$parameter_values - delta)) / 2)
  fitted <- unlist(lapply(sampled[c("recruitment", "N", "F", "M")], `[[`, "fitted"), use.names = FALSE)
  residual <- unlist(lapply(sampled[c("recruitment", "N", "F", "M")], `[[`, "est"), use.names = FALSE)
  expect_equal(residual - fitted, directional, tolerance = 1e-8)
  withr::with_preserve_seed({
    RNGkind("L'Ecuyer-CMRG"); set.seed(72)
    state <- .Random.seed; kind <- RNGkind()
    expect_equal(sampled, .tidy_process_residuals(fit, 721L))
    expect_identical(.Random.seed, state)
    expect_identical(RNGkind(), kind)
  })
})

test_that("shared predictions handle recruitment, plus groups, M start and maps", {
  for (process in c("iid", "rw", "ar1", "cor_iid", "cor_rw", "cor_ar1")) for (rec in c("iid", "rw", "ar1")) {
    fit <- .diagnostic_fixture(process, rec, curve = rec != "rw", mapped = TRUE)
    mode <- fit$obj$env$last.par
    uncertainty <- serialize(fit$sdrep, NULL)
    x <- .tidy_process_residuals(fit, 19L)
    expect_equal(x$status$status, "ok")
    expect_identical(fit$obj$env$last.par, mode)
    expect_identical(serialize(fit$sdrep, NULL), uncertainty)
    expect_true(all(x$M$year >= 1986 + endsWith(process, "rw")))
    expect_equal(length(unique(x$M$age_block)), ncol(fit$obj$env$parList(par = fit$parameter_values)$log_m))
    expect_false(any(x$M$is_proj))
    expect_false(any(x$F$is_proj))
    expect_true(all(x$N$age %in% fit$dat$ages[-1]))
    expect_equal(min(x$N$year), 1984 + endsWith(process, "rw"))
    p <- fit$obj$env$parList(par = fit$parameter_values)
    pop <- .population_states(p, fit$dat, fit$rep$Z, F = fit$rep$F, M = fit$rep$M)
    i <- fit$dat$rec$eligible
    s <- .rec_scale(p, fit$dat)
    u <- pop$log_R - pop$log_mu_R
    expected <- if (rec == "rw") (u[i] - u[i - 1L]) / s$sd else if (rec == "iid") u[i] / s$sd else
      c(u[i[1]] * sqrt(1 - s$phi^2), u[i[-1]] - s$phi * u[i[-length(i)]]) / s$sd
    expect_equal(x$recruitment$fitted, unname(expected[!fit$dat$is_proj[i]]))
    expect_equal(x, .tidy_process_residuals(fit, 19L))
  }
})

test_that("correlated N and M walks retain their own signed correlation and increment labels", {
  fit <- .diagnostic_fixture("cor_rw")
  z <- .tidy_process_residuals(fit, 19L)
  fit$sdrep <- NULL
  increments <- .tidy_process_deviations(fit)
  rho <- c(N = -.3, F = .4, M = .2)
  for (component in names(rho)) {
    d <- increments[[component]]
    expect_identical(unique(d$kind), "Annual log increment")
    k <- length(unique(d$year))
    expect_equal(z[[component]]$fitted[k + 1L],
      (d$est[k + 1L] - rho[[component]] * d$est[1L]) / sqrt(1 - rho[[component]]^2))
  }
})

test_that("invalid uncertainty is explicit and never replaced by fitted innovations", {
  fit <- .diagnostic_fixture()
  fit$sdrep <- NULL
  expect_warning(x <- .tidy_process_residuals(fit, 2), "unavailable")
  expect_named(x, "status")
  expect_equal(x$status$status, "unavailable")
  expect_true(length(.tidy_process_deviations(fit)) > 0L)
  fit <- .diagnostic_fixture()
  names(fit$parameter_values)[1] <- "wrong"
  expect_warning(.tidy_process_residuals(fit, 2), "ordering")
  fit <- .diagnostic_fixture()
  fit$sdrep$jointPrecision <- -fit$sdrep$jointPrecision
  expect_warning(x <- .tidy_process_residuals(fit, 2), "unavailable")
  expect_equal(x$status$status, "unavailable")
  expect_equal(.tidy_process_residuals(fit, 2, FALSE)$status$status, "disabled")
  expect_equal(.tidy_process_residuals(structure(list(), class = "tam_ref"), 2)$status$status, "reference")
  for (seed in list(NA, -1, 1.2, "a", c(1, 2))) expect_error(.validate_process_seed(seed), "integer")
})

test_that("tidy sampling is model-order independent and opt-out preserves outputs", {
  skip_if(is.null(default_fit))
  one <- tidy_tam(model_list = list(A = default_fit), process_seed = 42)
  two <- tidy_tam(model_list = list(B = default_fit, A = default_fit), process_seed = 42)
  for (component in c("recruitment", "N", "F")) {
    x <- two$process_residuals[[component]]
    expect_equal(one$process_residuals[[component]]$est, x$est[x$model == "A"])
  }
  off <- tidy_tam(default_fit, process_residuals = FALSE)
  on <- tidy_tam(default_fit)
  expect_equal(off[names(off) != "process_residuals"], on[names(on) != "process_residuals"])
  expect_equal(off$process_residuals$status$status, "disabled")
})

test_that("process_residuals exposes the existing joint-sample tables", {
  fit <- .diagnostic_fixture()
  expected <- stack_nested(list(fit = .tidy_process_residuals(fit, 123456L)),
    label = NULL)
  actual <- process_residuals(fit)
  expect_named(actual, c("recruitment", "N", "F", "M", "status"))
  expect_identical(actual, expected)
  expect_identical(actual$status$seed, 123456L)

  fit <- evaluation_fit
  expect_identical(process_residuals(fit, process_seed = 42L),
    tidy_tam(fit, process_seed = 42L)$process_residuals)
})

test_that("process_residuals labels and combines multiple models", {
  base <- .diagnostic_fixture()
  alternative <- .diagnostic_fixture(rec = "iid")
  fits <- list(Base = base, Alternative = alternative)
  expected <- stack_nested(lapply(fits, .tidy_process_residuals, seed = 42L))
  expect_identical(process_residuals(Base = base, Alternative = alternative,
    process_seed = 42L), expected)
  expect_identical(process_residuals(model_list = fits, process_seed = 42L), expected)
  expect_identical(process_residuals(model_list = fits["Base"])$status$model, "Base")
  labels <- process_residuals(model_list = list("2005" = base),
    label = "terminal", label_type = "character")
  expect_identical(labels$status$terminal, "2005")
})

test_that("process_residuals reproduces a draw and preserves the caller's random state", {
  fit <- .diagnostic_fixture()
  withr::with_seed(917L, {
    state <- .Random.seed
    kind <- RNGkind()
    draw <- process_residuals(fit, process_seed = 42L)
    expect_identical(draw, process_residuals(fit, process_seed = 42L))
    other <- process_residuals(fit, process_seed = 43L)
    expect_identical(draw$N$fitted, other$N$fitted)
    expect_false(identical(draw$N$est, other$N$est))
    expect_identical(.Random.seed, state)
    expect_identical(RNGkind(), kind)
  })
  expect_error(process_residuals(fit, process_seed = -1), "non-negative integer")
})

test_that("process_residuals reports deterministic models without residual tables", {
  fit <- description_test_fit()
  result <- process_residuals(fit)
  expect_named(result, "status")
  expect_identical(result$status$status, "deterministic")

  combined <- process_residuals(Fixed = fit, StateSpace = .diagnostic_fixture())
  expect_identical(combined$status$status, c("deterministic", "ok"))
  expect_true(all(combined$N$model == "StateSpace"))
})
