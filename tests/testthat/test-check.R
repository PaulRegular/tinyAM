make_check_fit <- function() {
  structure(list(
    opt = list(par = c(beta = 1), objective = 12, convergence = 0, message = "OK"),
    sdrep = list(
      par.fixed = c(beta = 1), gradient.fixed = 1e-5,
      cov.fixed = matrix(.1), pdHess = TRUE
    ),
    dat = list(), rep = list(log_pred = c(0, 1), sd_obs = c(.1, .2)),
    obs_pred = list(), grad_tol = 1e-2
  ), class = "tam_fit")
}

test_that("only historical parent SSB determines the stock-recruit check", {
  fit <- make_check_fit()
  expect_false("parent_ssb" %in% check_tam(fit)$numerical$check)
  fit$dat$rec <- list(type = "iid", curve = list(type = "bh", variant = "standard"), eligible = 2:5)
  fit$dat$is_proj <- c(FALSE, FALSE, FALSE, FALSE, TRUE)
  fit$rep$rec_log_parent <- log(c(100, 200, 300, NA_real_))
  expect_true(check_tam(fit)$is_converged)

  for (value in c(NaN, Inf, -Inf, -1000, 1000)) {
    fit$rep$rec_log_parent[2L] <- value
    checks <- check_tam(fit)
    expect_false(checks$is_converged)
    failed <- subset(checks$numerical, status != "pass")
    expect_identical(failed$check, "parent_ssb")
    expect_match(failed$detail, "1 of 3 historical")
  }
})

test_that("multiple-model checks preserve individual diagnostics and inputs", {
  base <- make_check_fit()
  alternative <- make_check_fit()
  alternative$opt$convergence <- 1L
  originals <- list(base, alternative)

  expect_silent(checks <- check_tam(base, alternative))
  expect_s3_class(checks, "tam_checks")
  expect_named(checks, c("base", "alternative"))
  expect_identical(checks$base, check_tam(base))
  expect_identical(checks$alternative, check_tam(alternative))
  expect_true(checks$base$is_converged)
  expect_false(checks$alternative$is_converged)
  expect_identical(list(base, alternative), originals)

  labeled <- check_tam(Base = base, Alternative = alternative)
  expect_named(labeled, c("Base", "Alternative"))
  expect_identical(labeled$Base, checks$base)
  mixed <- check_tam(base, Other = alternative)
  expect_named(mixed, c("base", "Other"))
  expect_identical(check_tam(fit = base), checks$base)
  expect_identical(check_tam(Base = base), checks$base)
})

test_that("explicit model lists keep a stable collection shape", {
  base <- make_check_fit()
  alternative <- make_check_fit()
  models <- list(Base = base, Alternative = alternative)
  checks <- check_tam(model_list = models)
  expect_s3_class(checks, "tam_checks")
  expect_named(checks, names(models))
  expect_identical(unclass(checks), lapply(models, check_tam))
  single <- check_tam(model_list = models[1L])
  expect_s3_class(single, "tam_checks")
  expect_length(single, 1L)
  expect_identical(single$Base, check_tam(base))
})

test_that("multiple-model controls respect each fit and named overrides", {
  base <- make_check_fit()
  alternative <- make_check_fit()
  base$sdrep$gradient.fixed <- alternative$sdrep$gradient.fixed <- .005
  alternative$grad_tol <- .001
  checks <- check_tam(base, alternative)
  expect_true(checks$base$is_converged)
  expect_false(checks$alternative$is_converged)
  expect_equal(checks$base$grad_tol, .01)
  expect_equal(checks$alternative$grad_tol, .001)

  detailed <- check_tam(base, alternative, grad_tol = .01, detailed = TRUE)
  expect_true(all(vapply(detailed, `[[`, logical(1), "is_converged")))
  expect_identical(detailed$base, check_tam(base, grad_tol = .01, detailed = TRUE))
  expect_identical(detailed$alternative, check_tam(alternative, grad_tol = .01, detailed = TRUE))
  expect_false(is.null(detailed$base$curvature))
  expect_false(is.null(detailed$alternative$curvature))
})

test_that("multiple-model input errors identify ambiguous or invalid calls", {
  fit <- make_check_fit()
  expect_error(check_tam(), "No models")
  expect_error(check_tam(model_list = list()), "non-empty")
  expect_error(check_tam(model_list = list(fit)), "named list")
  expect_error(check_tam(fit, model_list = list(Base = fit)), "not both")
  expect_error(check_tam(Base = fit, Base = fit), "unique")
  expect_error(check_tam(fit, fit), "unique")
  expect_error(check_tam(fit, Other = 1), "tam_fit")
  reference <- structure(list(), class = "tam_ref")
  expect_error(check_tam(fit, reference), "tam_fit")
  expect_error(check_tam(fit, Other = fit, grad_tol = 0), "positive finite")
  expect_error(check_tam(fit, Other = fit, detailed = NA), "TRUE or FALSE")
})

test_that("collection printing labels every model without changing results", {
  base <- make_check_fit()
  alternative <- make_check_fit()
  alternative$opt$convergence <- 1L
  checks <- check_tam(Base = base, Alternative = alternative)
  messages <- character()
  output <- capture.output(withCallingHandlers(
    printed <- withVisible(print(checks)),
    message = function(m) {
      messages <<- c(messages, conditionMessage(m))
      invokeRestart("muffleMessage")
    }
  ))
  text <- paste(c(output, messages), collapse = "\n")
  expect_match(text, "Base")
  expect_match(text, "Alternative")
  expect_match(text, "Numerical convergence: passed")
  expect_match(text, "Numerical convergence: not passed")
  expect_false(printed$visible)
  expect_identical(printed$value, checks)
})

test_that("numerical diagnostics include optimizer status and use one tolerance", {
  fit <- make_check_fit()
  original <- fit
  checks <- check_tam(fit)
  expect_s3_class(checks, "tam_check")
  expect_true(checks$is_converged)
  expect_true(all(checks$numerical$status == "pass"))
  expect_identical(fit, original)
  expect_message(print(checks), "Numerical convergence: passed")
  fit$opt$convergence <- 1
  expect_false(check_tam(fit)$is_converged)
  expect_identical(check_tam(fit)$numerical$status[1], "fail")
  fit$opt$convergence <- 0
  fit$sdrep$gradient.fixed <- .005
  expect_true(check_tam(fit)$is_converged)
  expect_false(check_tam(fit, grad_tol = .001)$is_converged)
})

test_that("unavailable and non-finite numerical information cannot pass", {
  fit <- make_check_fit()
  for (field in c("objective", "par")) {
    bad <- fit
    bad$opt[[field]][] <- Inf
    expect_false(check_tam(bad)$is_converged)
  }
  for (gradient in c(NA_real_, NaN, Inf, -Inf, .1)) {
    bad <- fit
    bad$sdrep$gradient.fixed <- gradient
    expect_false(check_tam(bad)$is_converged)
  }
  bad <- fit
  bad$sdrep$pdHess <- FALSE
  expect_false(check_tam(bad)$is_converged)
  bad <- fit
  bad$sdrep$cov.fixed[] <- NA_real_
  expect_false(check_tam(bad)$is_converged)
  bad <- fit
  bad$sdrep <- NULL
  bad$gradient <- 1e-5
  bad$sdreport_error <- "Uncertainty calculation failed."
  checks <- check_tam(bad)
  expect_false(checks$is_converged)
  expect_true(any(checks$numerical$status == "not_assessed"))
  expect_true(any(checks$numerical$detail == bad$sdreport_error))
  bad <- fit
  bad$rep$sd_obs[1] <- 0
  expect_false(check_tam(bad)$is_converged)
  bad <- fit
  bad$opt <- NULL
  expect_false(check_tam(bad)$is_converged)
})

test_that("bound-adjusted gradients retain raw and non-finite derivatives", {
  fit <- make_check_fit()
  fit$opt$par <- c(dq = 0)
  fit$sdrep$par.fixed <- fit$opt$par
  fit$sdrep$gradient.fixed <- 2
  checks <- check_tam(fit)
  expect_true(checks$is_converged)
  expect_equal(checks$max_gradient, 0)
  expect_equal(checks$raw_max_gradient, 2)
  expect_equal(fit$sdrep$gradient.fixed, 2)
  expect_true(checks$active_bounds)
  expect_true("active_bounds" %in% checks$advisories$issue)
  for (gradient in c(-2, Inf, NaN)) {
    fit$sdrep$gradient.fixed <- gradient
    expect_false(check_tam(fit)$is_converged)
  }
  fit$opt$par <- c(beta = 1)
  fit$bounds <- list(lower = -Inf, upper = 1)
  fit$sdrep$gradient.fixed <- -2
  expect_true(check_tam(fit)$is_converged)
  fit$sdrep$gradient.fixed <- 2
  expect_false(check_tam(fit)$is_converged)
})

test_that("structural checks distinguish redundancies from convergence", {
  fit <- make_check_fit()
  fit$dat <- list(
    obs = list(index = data.frame(obs = 1:3, year = 2000:2002)),
    index_settings = list(q_link = "log"), q_modmat = matrix(1, 3, 2)
  )
  checks <- check_tam(fit)
  expect_true(checks$is_converged)
  expect_identical(checks$structural_status, "issues")
  expect_match(checks$structural$detail, "Rank 1 of 2")
  fit$dat$q_modmat <- cbind(1, c(1, 2, 3))
  expect_identical(check_tam(fit)$structural_status, "no_known_issues")
  fit$dat$q_modmat <- cbind(1, c(1, 2, 3) * 1e9)
  expect_identical(check_tam(fit)$structural_status, "no_known_issues")
  fit$dat$q_modmat <- matrix(1, 3, 2)
  fit$parameter_map <- list(log_q = factor(c(1, NA)))
  expect_identical(check_tam(fit)$structural_status, "no_known_issues")
  fit$dat$obs$index$obs[] <- NA_real_
  expect_identical(check_tam(fit)$structural_status, "not_assessed")
})

test_that("residual summaries exclude projections, zero and missing observations", {
  fit <- make_check_fit()
  fit$obs_pred$index <- data.frame(
    survey = "A", age = 2, year = 2000:2014,
    obs = c(rep(1, 12), 0, NA, 1), std_res = c(rep(1, 12), 9, 9, 9),
    is_proj = c(rep(FALSE, 14), TRUE)
  )
  checks <- check_tam(fit)
  expect_equal(checks$residuals$n, 12)
  expect_equal(checks$residuals$mean, 1)
  expect_equal(checks$residuals$max_abs, 1)
  expect_true(checks$is_converged)
  expect_true("residual_location" %in% checks$advisories$issue)
  expect_true("residual_spread" %in% checks$advisories$issue)
  fit$obs_pred$index$year <- seq(2000, by = 2, length.out = 15)
  fit$obs_pred$index$std_res <- seq_len(15)
  expect_true(is.na(check_tam(fit)$residuals$lag1))
})

test_that("detailed curvature checks describe weak directions without refitting", {
  fit <- make_check_fit()
  fit$opt$par <- c(a = 1, b = 1)
  fit$sdrep$par.fixed <- fit$opt$par
  fit$sdrep$gradient.fixed <- c(0, 0)
  fit$sdrep$cov.fixed <- diag(c(1, 1000))
  expect_null(check_tam(fit)$curvature)
  checks <- check_tam(fit, detailed = TRUE)
  expect_true(checks$is_converged)
  expect_equal(checks$curvature$hessian_condition, 1000)
  expect_identical(checks$curvature$weak_direction$parameter[1], "b")
  fit$sdrep$cov.fixed <- matrix(c(1, .99, .99, 1), 2)
  checks <- check_tam(fit, detailed = TRUE)
  expect_true("parameter_correlation" %in% checks$advisories$issue)
  expect_equal(checks$curvature$correlations$correlation, .99)
})

test_that("check_tam validates its public arguments", {
  expect_error(check_tam(list()), "tam_fit")
  expect_error(check_tam(structure(list(), class = "tam_ref")), "tam_fit")
  for (tol in list(0, -1, NA_real_, c(.1, .2), "small")) {
    expect_error(check_tam(make_check_fit(), grad_tol = tol), "positive finite")
  }
  expect_error(check_tam(make_check_fit(), detailed = NA), "TRUE or FALSE")
  expect_false("check_convergence" %in% getNamespaceExports("tinyAM"))
})

test_that("uncertainty failures preserve estimates without inventing SEs", {
  fit <- default_fit
  estimates <- as.list(fit$sdrep, "Estimate")
  fit$sdrep <- NULL
  fit$sdreport_error <- "test failure"
  expect_false(check_tam(fit)$is_converged)
  tab <- tidy_par(fit)
  expect_true(all(is.na(tab$fixed$se)))
  expect_true(all(is.na(tab$fixed$lwr)))
  expect_equal(tinyAM:::.tam_parameter_summary(fit, "Estimate"), estimates)
  pop <- tidy_pop(fit)
  expect_equal(pop$ssb$est, unname(fit$rep$S_total))
  expect_true(all(is.na(pop$ssb$se)))
  expect_error(tinyAM:::.draw_fixed(fit), "successful uncertainty")
  expect_equal(tinyAM:::.draw_none(fit), estimates)
})

test_that("fit_tam retains a usable fit when sdreport fails", {
  local_mocked_bindings(sdreport = function(...) stop("Deliberate uncertainty failure"))
  expect_warning(fit <- update(default_fit,
    silent = TRUE,
    start_par = as.list(default_fit$sdrep, "Estimate")
  ), "Numerical convergence")
  expect_s3_class(fit, "tam_fit")
  expect_null(fit[["sdrep"]])
  expect_match(fit$sdreport_error, "Deliberate uncertainty failure")
  expect_false(fit$is_converged)
  expect_true(all(is.finite(fit$pop$ssb$est)))
  expect_true(all(is.na(fit$pop$ssb$se)))
  expect_true(all(is.na(fit$fixed_par$se)))
})

test_that("mortality uncertainty advisories do not change numerical convergence", {
  fit <- make_check_fit()
  p <- c(
    log_sd_mu_M_ar1_year = log(.12), log_sd_m = log(.06),
    logit_phi_mu_M_ar1_year = qlogis(.65)
  )
  fit$opt$par <- fit$sdrep$par.fixed <- p
  fit$sdrep$gradient.fixed <- rep(0, 3)
  fit$sdrep$cov.fixed <- diag(c(.1, 1, 1)^2)
  fit$dat$M_settings <- list(process = "iid")
  fit$dat$M_terms <- list(list(
    id = "M_ar1_year", sd_parameter = names(p)[1],
    phi_parameter = names(p)[3]
  ))
  original <- fit
  expect_silent(checks <- check_tam(fit))
  expect_identical(fit, original)
  expect_true(checks$is_converged)
  expect_true(all(c(
    "M_variance_separation", "formula_AR1_uncertainty",
    "formula_SD_uncertainty"
  ) %in% checks$advisories$issue))
  expect_match(
    checks$advisories$detail[checks$advisories$issue == "formula_SD_uncertainty"],
    "log_sd_m"
  )
  expect_message(print(checks), "Persistence is weakly estimated")
  fit$sdrep$cov.fixed <- diag(rep(.01, 3))
  checks <- check_tam(fit)
  expect_false(any(grepl("uncertainty$", checks$advisories$issue)))
  fit$sdrep$cov.fixed <- diag(c(.1, 1, 1)^2)
  fit$sdrep$pdHess <- FALSE
  expect_equal(nrow(tinyAM:::.formula_uncertainty_advisories(fit)), 0)
  expect_false(check_tam(fit)$is_converged)
  fit$sdrep <- NULL
  expect_equal(nrow(tinyAM:::.formula_uncertainty_advisories(fit)), 0)
})

test_that("q process uncertainty uses the same thresholds without changing convergence", {
  fit <- make_check_fit()
  p <- c(log_sd_q_ar1_year = log(.18), logit_phi_q_ar1_year = qlogis(.65))
  fit$opt$par <- fit$sdrep$par.fixed <- p
  fit$sdrep$gradient.fixed <- c(0, 0)
  fit$sdrep$cov.fixed <- diag(c(1, 1)^2)
  fit$dat$q_terms <- list(list(
    id = "ar1_year", type = "ar1",
    sd_parameter = names(p)[1], phi_parameter = names(p)[2]
  ))
  original <- fit
  expect_silent(checks <- check_tam(fit))
  expect_true(checks$is_converged)
  expect_identical(fit, original)
  expect_true(all(c("formula_AR1_uncertainty", "formula_SD_uncertainty") %in% checks$advisories$issue))
  expect_match(paste(checks$advisories$detail, collapse = " "), "ar1_year")
  fit$sdrep$cov.fixed <- diag(c(.01, .01))
  expect_equal(nrow(tinyAM:::.formula_uncertainty_advisories(fit)), 0)
  fit$sdrep$cov.fixed <- diag(c(NA_real_, 1))
  expect_false("formula_SD_uncertainty" %in% tinyAM:::.formula_uncertainty_advisories(fit)$issue)
  fit$sdrep$pdHess <- FALSE
  expect_equal(nrow(tinyAM:::.formula_uncertainty_advisories(fit)), 0)
})

test_that("logistic support uses observed ranges, group-specific midpoints and uncertainty", {
  d <- expand.grid(age = 1:5, survey = c("A", "B"))
  d$obs <- 1
  d$is_proj <- FALSE
  design <- tinyAM:::.parse_q_formula(~ survey + logistic(age, by = survey), d)
  fit <- make_check_fit()
  fit$dat <- c(list(obs = list(index = d)), design)
  nm <- paste0("q_a50_", design$q_terms[[1]]$id)
  fit$opt$par <- fit$sdrep$par.fixed <- setNames(c(3, 8), rep(nm, 2))
  fit$sdrep$gradient.fixed <- c(0, 0)
  fit$sdrep$cov.fixed <- diag(c(3, 3)^2)
  original <- fit
  expect_silent(checks <- check_tam(fit))
  expect_true(checks$is_converged)
  expect_identical(fit, original)
  advice <- subset(checks$advisories, issue == "logistic_support")
  expect_equal(nrow(advice), 1)
  expect_match(advice$detail, "group B")
  expect_match(advice$detail, "1 to 5")
  fit$sdrep$cov.fixed <- diag(c(.1, .1)^2)
  expect_equal(nrow(tinyAM:::.formula_uncertainty_advisories(fit)), 0)
  fit$sdrep$cov.fixed <- diag(c(3, 3)^2)
  # Outlying unobserved/projection rows cannot make the midpoint look supported.
  fit$dat$obs$index <- rbind(
    d, transform(d[1, ], age = 20, survey = "B", obs = NA),
    transform(d[1, ], age = 20, survey = "B", obs = 0),
    transform(d[1, ], age = 20, survey = "B", is_proj = TRUE)
  )
  fit$dat$q_terms[[1]]$groups[[2]]$rows <- c(6:10, 11:13)
  expect_equal(nrow(tinyAM:::.formula_uncertainty_advisories(fit)), 1)
  fit$sdrep$pdHess <- FALSE
  expect_equal(nrow(tinyAM:::.formula_uncertainty_advisories(fit)), 0)
})
