hindcast_fixture <- function() {
  d <- expand.grid(year = 2000:2005, age = 2:4)
  d$obs <- d$age
  w <- d; w$obs <- 2
  index <- d[d$age <= 3, ]; index$survey <- "Survey"
  index$obs <- exp(index$year - 2000 + index$age)
  index$pred <- index$obs; index$is_proj <- FALSE
  index$sd <- 0.2
  index$unit <- "fish"
  classed <- list(dat = list(years = 2000:2005, ages = 2:3, plus_ages = 3:4,
    is_proj = rep(FALSE, 6)), grad_tol = .01,
    refit_args = list(data = list(catch = d, weight = w)),
    obs_pred = list(index = index, catch = index), is_converged = TRUE)
  class(classed) <- c("tam_fit", "list")
  classed
}

mock_hindcast_update <- function(object, years, proj_settings, start_par, ...) {
  r <- object
  r$used_start <- start_par
  future <- if (is.null(proj_settings)) numeric() else max(years) + seq_len(proj_settings$n_proj)
  r$dat$years <- c(years, future)
  r$dat$is_proj <- c(rep(FALSE, length(years)), rep(TRUE, length(future)))
  r$used_projection <- proj_settings
  r$obs_pred <- lapply(object$obs_pred, function(d) {
    d <- d[d$year %in% c(years, future), ]
    d$is_proj <- d$year %in% future
    d$pred <- d$obs * 1.1
    d$obs[d$is_proj] <- NA_real_
    d
  })
  r
}
mock_hindcast_tidy <- function(model_list, ...) {
  stack <- function(type) do.call(rbind, lapply(names(model_list), function(n) {
    d <- model_list[[n]]$obs_pred[[type]]; d$fold <- as.numeric(n); d
  }))
  ssb <- do.call(rbind, lapply(names(model_list), function(n) {
    d <- model_list[[n]]$dat
    data.frame(year = d$years, is_proj = d$is_proj, est = 100, fold = as.numeric(n))
  }))
  list(obs_pred = list(index = stack("index"), catch = stack("catch")), pop = list(ssb = ssb))
}

test_that("hindcast controls preserve raw plus ages and recycle by horizon", {
  f <- hindcast_fixture(); before <- f
  expect_equal(.hindcast_controls(f, 2004:2005, .retro_projection(NULL))$target, c(18, 18))
  expect_identical(f, before)
  f$refit_args$data$catch$obs[1] <- NA
  expect_match(.hindcast_controls(f, 2000:2001, .retro_projection(NULL))$error[1], "incomplete")
  s <- .retro_projection(list(n_proj = 2, F_mult = .8))
  expect_equal(.hindcast_controls(f, 2000:2001, s)$target, c(.8, .8))
  expect_equal(s$F_mult, .8)
  expect_null(s$catch)
  expect_error(.retro_projection(list(catch = 10, F_mult = 1)), "not both")
  expect_error(.retro_projection(list(n_proj = 3, catch = c(1, 2))), "numeric catch")
  for (x in list(c(.8,1),-1,Inf,NA_real_,numeric())) {
    expect_error(.retro_projection(list(F_mult=x)), "one finite")
  }
  expect_equal(.retro_projection(list(n_mean=3))$catch,"observed")
})

test_that("single and multiple model hindcasts retain forecasts and diagnostics", {
  local_mocked_bindings(update = mock_hindcast_update, tidy_tam = mock_hindcast_tidy,
    check_tam = function(...) list(is_converged = TRUE))
  future::plan(future::sequential)
  f <- hindcast_fixture(); before <- f
  h <- fit_hindcast(f, folds = 2, progress = FALSE)
  expect_s3_class(h, "tam_retro")
  expect_identical(f, before)
  expect_identical(h$fits$f[["2003"]]$used_start, f)
  overall <- subset(h$scores, type == "index" & level == "overall" & is.na(horizon))
  expect_equal(overall$RMSE, log(1.1))
  expect_equal(overall$MASE, log(1.1))
  expect_equal(h$fold_diagnostics$n_scored_index, c(2, 2, 0))
  expect_equal(h$projection_controls$target, c(18, 18))
  expect_null(h$fits$f[["2005"]]$used_projection)
  expect_equal(h$fits$f[["2003"]]$used_projection, list(n_proj = 1, n_mean = 1, catch = 18))
  expect_output(print(h), "RMSE")
  multi <- fit_hindcast(f, same = f, folds = 2, progress = FALSE, start_from_fit = FALSE,
    proj_settings = list(n_proj = 3, n_mean = 3, F_mult = .8))
  expect_null(multi$fits$f[["2003"]]$used_start)
  expect_equal(names(multi$fits), c("f", "same"))
  expect_true(multi$comparable)
  expect_equal(multi$fold_diagnostics$available_n_proj, rep(c(2, 1, 0), 2))
  expect_equal(multi$fits$f[["2003"]]$used_projection,
    list(n_proj = 2, n_mean = 3, F_mult = c(.8, .8)))
  expect_true(all(c(1, 2) %in% multi$forecast_pairs$index$horizon))
  expect_true(all(c("model", "fold", "horizon") %in% names(multi$pop$ssb)))
  expect_true(all(multi$forecast_pairs$index$baseline_year <= multi$forecast_pairs$index$fold))
  retro <- fit_retro(f, folds = 1, progress = FALSE)
  expect_identical(retro$fits$f[["2004"]]$used_start, f)
  expect_true(all(vapply(retro$fits$f, function(x) !any(x$dat$is_proj), logical(1))))
  expect_equal(nrow(retro$scores), 0L)
  expect_equal(fit_hindcast(f,hindcast=FALSE,folds=1,progress=FALSE),retro)
  expect_error(fit_hindcast(f,hindcast=FALSE,proj_settings=list(n_proj=1)),"only when")
  expect_equal(fit_retro(f,hindcast=TRUE,folds=2,progress=FALSE)$scores,h$scores)
  expect_identical(eval(formals(fit_hindcast)$proj_settings),list(n_proj=1,n_mean=1,catch="observed"))
  expect_error(fit_retro(f, proj_settings = list(n_mean = 3)), "only when")
  expect_error(fit_hindcast(f, F_mult = 1), "tam_fit")
})

test_that("missing targets and all-failed runs remain inspectable", {
  local_mocked_bindings(update = mock_hindcast_update, tidy_tam = mock_hindcast_tidy,
    check_tam = function(...) list(is_converged = TRUE))
  future::plan(future::sequential)
  f <- hindcast_fixture()
  f$refit_args$data$catch$obs[which(f$refit_args$data$catch$year == 2004)[1]] <- NA_real_
  expect_warning(h <- fit_hindcast(f, folds = 2, progress = FALSE), "failed")
  expect_match(h$fold_diagnostics$error[1], "incomplete")
  expect_null(h$fits$f[["2003"]])
  expect_true("2003" %in% names(h$fits$f))
  local_mocked_bindings(check_tam = function(...) list(is_converged = FALSE))
  expect_warning(h <- fit_hindcast(f, folds = 1, progress = FALSE), "failed")
  expect_equal(nrow(h$scores), 0L)
  expect_equal(nrow(h$fold_diagnostics), 2L)
  expect_output(print(h), "NA")
})

test_that("fold messages and warnings are grouped after progress finishes", {
  local_mocked_bindings(update = function(object, years, ...) {
    cli::cli_inform("Use the alternative start.")
    cli::cli_warn("Projected F has a lower limit.")
    if (isTRUE(object$fail) && max(years) == 2004) {
      cli::cli_abort("Projection failed at this starting value.")
    }
    mock_hindcast_update(object, years, ...)
  }, tidy_tam = mock_hindcast_tidy, check_tam = function(...) list(is_converged = TRUE))
  old_plan <- future::plan(future::sequential)
  withr::defer(future::plan(old_plan))
  events <- character()
  handler <- progressr::make_progression_handler("folds", reporter = list(
    initiate = function(...) events <<- c(events, "start"),
    finish = function(...) events <<- c(events, "finish")
  ), enable = TRUE)
  withr::local_options(list(progressr.handlers = list(handler), cli.width = 100))

  f <- hindcast_fixture()
  other <- f
  other$fail <- TRUE
  for (run in list(fit_hindcast, fit_retro)) {
    events <- messages <- warnings <- character()
    result <- withCallingHandlers(
      run(f, other = other, folds = 2, progress = TRUE),
      message = function(m) {
        events <<- c(events, "message")
        messages <<- c(messages, conditionMessage(m))
        invokeRestart("muffleMessage")
      },
      warning = function(w) {
        events <<- c(events, "warning")
        warnings <<- c(warnings, conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    )

    expect_identical(events[1:4], c("start", "finish", "message", "warning"))
    expect_length(messages, 1L)
    expect_match(messages, "Use the alternative start. [f (2003-2004), other (2003-2004)]",
      fixed = TRUE)
    expect_match(warnings[1], "Excluded other (2004) from scores.",
      fixed = TRUE)
    expect_match(warnings[1], "Projected F has a lower limit. [f (2003-2004), other (2003-2004)]",
      fixed = TRUE)

    d <- result$fold_diagnostics
    expect_equal(d$messages, rep(c("Use the alternative start.", "Use the alternative start.", ""), 2))
    expect_equal(d$warnings, rep(c("Projected F has a lower limit.", "Projected F has a lower limit.", ""), 2))
    expect_identical(d$error[d$model == "other" & d$fold == 2004],
      "Projection failed at this starting value.")
  }
})

test_that("validation cases are compared without ranking", {
  local_mocked_bindings(update = mock_hindcast_update, tidy_tam = mock_hindcast_tidy,
    check_tam = function(...) list(is_converged = TRUE))
  future::plan(future::sequential)
  f <- hindcast_fixture(); other <- f
  other$obs_pred$index$obs[1] <- other$obs_pred$index$obs[1] * 2
  # Change an actual validation observation, not an unused historical observation.
  other$obs_pred$index$obs[other$obs_pred$index$year == 2005] <- 10
  expect_warning(h <- fit_hindcast(f, other = other, folds = 1, progress = FALSE), "not directly comparable")
  expect_false(h$comparable)
  expect_false("rank" %in% names(h$scores))
  a <- formals(fit_retro); b <- formals(fit_hindcast)
  a$hindcast <- b$hindcast <- NULL
  a$proj_settings <- b$proj_settings <- NULL
  expect_identical(a, b)
})

test_that("comparability follows the positive-value mask used by log scores", {
  local_mocked_bindings(update = function(object, ...) {
    r <- mock_hindcast_update(object, ...)
    if (isTRUE(object$zero_forecast)) r$obs_pred$index$pred[r$obs_pred$index$is_proj] <- 0
    r
  }, tidy_tam = mock_hindcast_tidy, check_tam = function(...) list(is_converged = TRUE))
  future::plan(future::sequential)
  f <- hindcast_fixture(); zero <- f; zero$zero_forecast <- TRUE
  expect_warning(h <- fit_hindcast(f, zero = zero, folds = 1, progress = FALSE), "not directly comparable")
  expect_false(h$comparable)
})

test_that("hindcasts report delta occurrence alongside positive index scores", {
  local_mocked_bindings(update = mock_hindcast_update, tidy_tam = mock_hindcast_tidy,
    check_tam = function(...) list(is_converged = TRUE))
  future::plan(future::sequential)
  f <- hindcast_fixture()
  i <- f$obs_pred$index
  i$family <- "delta_lognormal"
  i$p_zero <- .25
  i$is_structural <- FALSE
  i$log_pred_positive <- log(i$obs)
  i$obs[i$year == 2005 & i$age == 3] <- 0
  f$obs_pred$index <- i
  h <- fit_hindcast(f, folds = 1, progress = FALSE)
  expect_true(h$occurrence_comparable)
  expect_equal(h$fold_diagnostics$n_scored_index, c(1, 0))
  overall <- subset(h$scores, type == "index" & level == "overall" & is.na(horizon))
  expect_equal(overall$RMSE, 0)
  occurrence <- subset(h$occurrence_scores, type == "index" & level == "overall" & is.na(horizon))
  expect_equal(occurrence$n, 2L)
  expect_equal(occurrence$n_zero, 1L)
  expect_equal(occurrence$Brier, mean(c(.25^2, .75^2)))
  expect_equal(nrow(h$forecast_pairs$occurrence), 2L)
})

test_that("the main summary uses common passing peels and matched forecast cases", {
  local_mocked_bindings(update = function(object, years, ...) {
    r <- mock_hindcast_update(object, years, ...)
    d <- r$obs_pred$index
    projected <- d$is_proj
    if (max(years) %in% c(2001, 2004)) {
      d$pred[projected] <- d$pred[projected] * 10
    } else if (isTRUE(object$alternative)) {
      d$pred[projected] <- d$pred[projected] * 2 / 1.1
      if (max(years) == 2002) d$pred[projected & d$age == 3] <- NA_real_
    }
    r$obs_pred$index <- d
    r
  }, tidy_tam = function(model_list, ...) {
    result <- mock_hindcast_tidy(model_list, ...)
    d <- result$pop$ssb
    terminal <- !d$is_proj & d$year == d$fold & d$fold < 2005
    terminal_ssb <- c(`2001` = 150, `2002` = 110, `2003` = 130, `2004` = 170)
    d$est[terminal] <- terminal_ssb[as.character(d$fold[terminal])]
    result$pop$ssb <- d
    result
  }, check_tam = function(fit, ...) {
    list(is_converged = !.terminal_year(fit) %in% fit$fail_year)
  })
  future::plan(future::sequential)
  f <- hindcast_fixture()
  f$fail_year <- 2001
  other <- f
  other$alternative <- TRUE
  other$fail_year <- 2004

  hind <- suppressWarnings(fit_hindcast(f, other = other, folds = 4, progress = FALSE))
  summary <- .retro_summary(hind)
  expect_equal(summary$requested_peels, 4)
  expect_equal(summary$common_peels, 2)
  expect_equal(summary$scored_peels, 2)
  d <- f$obs_pred$index
  cases <- subset(d, year == 2004 | (year == 2003 & age == 2))
  by_age <- split(cases$obs, cases$age)
  base_mae <- vapply(split(d$obs, d$age), function(y) mean(abs(diff(y))), numeric(1))
  relative_error <- c(1.1, 2) * exp(0.2^2 / 2) - 1
  sum_mae <- sum(vapply(by_age, mean, numeric(1)))
  pooled_rmse <- sqrt(mean(vapply(by_age, function(y) mean(y^2), numeric(1))))
  expect_equal(summary$table$RMSE, pooled_rmse * relative_error)
  expect_equal(summary$table$MASE, sum_mae * relative_error / sum(base_mae))
  expect_equal(summary$table$n, c(3, 3))
  expect_equal(summary$table$n_benchmark, c(10, 10))
  expect_equal(summary$table$scored_folds, c(2, 2))
  expect_equal(summary$table$failed_folds, c(1, 1))
  expect_false("log_RMSE" %in% names(summary$table))
  first <- subset(summary$pairs, model == "f")
  expect_setequal(paste(first$year, first$age), c("2003 2", "2004 2", "2004 3"))
  expect_equal(nrow(summary$age_scores), 4L)
  expect_false(hind$comparable)
  full <- subset(hind$scores, model == "f" & type == "index" &
    level == "overall" & is.na(horizon))
  expect_equal(full$n, 6)
  expect_gt(full$RMSE, log(1.1))
  printed <- capture.output(expect_no_warning(
    expect_message(print(hind), "matching.*survey")))
  expect_true(any(grepl("RMSE", printed)))

  # Older saved results still have the raw forecasts and reference fits.
  saved <- hind
  saved$forecast_pairs$index_age <- NULL
  saved$survey_age_benchmark <- NULL
  saved_summary <- .retro_summary(saved)
  expect_equal(saved_summary$table, summary$table)
  expect_equal(saved_summary$age_scores, summary$age_scores)

  other$dat$plus_ages <- 3L
  different_plus <- suppressWarnings(fit_hindcast(f, other = other, folds = 4, progress = FALSE))
  expect_equal(.retro_summary(different_plus)$scored_peels, 0)
  other$dat$plus_ages <- f$dat$plus_ages

  # Equal totals can come from different observed age records.
  index <- other$obs_pred$index
  changed <- index$year == 2004
  index$obs[changed] <- index$obs[changed] + ifelse(index$age[changed] == 2, 1, -1)
  other$obs_pred$index <- index
  hind <- suppressWarnings(fit_hindcast(f, other = other, folds = 4, progress = FALSE))
  summary <- .retro_summary(hind)
  expect_equal(summary$common_peels, 2)
  expect_equal(summary$scored_peels, 1)
  expect_equal(summary$table$n, c(1, 1))
  expect_equal(summary$pairs$year, rep(2003, 2))
  expect_equal(summary$pairs$age, rep(2, 2))
  invisible(capture.output(expect_warning(
    expect_message(print(hind), "matching.*survey"), "half|50%")))

  other$obs_pred$index <- f$obs_pred$index
  other$obs_pred$index$unit <- "thousand fish"
  hind <- suppressWarnings(fit_hindcast(f, other = other, folds = 4, progress = FALSE))
  expect_equal(.retro_summary(hind)$scored_peels, 0)
  invisible(capture.output(expect_warning(
    expect_message(print(hind), "No matching.*survey"), "half|50%")))
})

test_that("at-age scores retain sampled zeros and use exact observed calendar lags", {
  local_mocked_bindings(update = function(object, ...) {
    r <- mock_hindcast_update(object, ...)
    d <- r$obs_pred$index
    d$pred[d$is_proj] <- 1
    if (isTRUE(object$zero_aware)) d$pred_mean[d$is_proj] <- 3
    r$obs_pred$index <- d
    r
  }, tidy_tam = mock_hindcast_tidy, check_tam = function(...) list(is_converged = TRUE))
  future::plan(future::sequential)
  f <- hindcast_fixture()
  d <- f$obs_pred$index
  d$obs[d$age == 2] <- c(1, 2, 0, 1, 8, 6)
  d$obs[d$age == 3] <- c(1, 4, 0, NA_real_, 0, 6)
  f$obs_pred$index <- d
  delta <- f
  delta$zero_aware <- TRUE
  delta$obs_pred$index$family <- "delta_lognormal"
  delta$obs_pred$index$pred_mean <- 3

  hind <- fit_hindcast(f, delta = delta, folds = 4, progress = FALSE,
    proj_settings = list(n_proj = 2))
  summary <- .retro_summary(hind)
  ordinary <- subset(summary$table, model == "f")
  ordinary <- ordinary[order(ordinary$horizon), ]
  zero_aware <- subset(summary$table, model == "delta")
  zero_aware <- zero_aware[order(zero_aware$horizon), ]
  expect_equal(ordinary$horizon, c(1, 2))
  expect_equal(ordinary$unit, rep("fish", 2))
  expect_equal(ordinary$n, c(7, 5))
  expect_equal(ordinary$n_benchmark, c(8, 6))
  observed <- list(list(c(0, 1, 8, 6), c(0, 0, 6)),
    list(c(1, 8, 6), c(0, 6)))
  benchmark <- c(13 / 5 + 13 / 3, 15 / 4 + 1 / 2)
  for (s in list(ordinary, zero_aware)) {
    forecast <- if (s$model[1] == "f") exp(0.2^2 / 2) else 3
    errors <- lapply(observed, function(h) lapply(h, function(y) y - forecast))
    sum_mae <- vapply(errors, function(h) {
      sum(vapply(h, function(e) mean(abs(e)), numeric(1)))
    }, numeric(1))
    pooled_rmse <- vapply(errors, function(h) {
      sqrt(mean(vapply(h, function(e) mean(e^2), numeric(1))))
    }, numeric(1))
    expect_equal(s$RMSE, pooled_rmse)
    expect_equal(s$MASE, sum_mae / benchmark)
    expect_equal(s$n, ordinary$n)
    expect_equal(s$n_benchmark, ordinary$n_benchmark)
  }
  age_three <- subset(summary$age_scores, model == "f" & age == 3)
  age_three <- age_three[order(age_three$horizon), ]
  expect_equal(age_three$n, c(3, 2))
  expect_equal(age_three$n_benchmark, c(3, 2))
  expect_true(any(summary$pairs$year == 2003 & summary$pairs$age == 2))
  expect_false(any(summary$pairs$year == 2003 & summary$pairs$age == 3))

  totals <- hind$forecast_pairs$aggregate_index
  expect_equal(sort(unique(totals$year)), c(2002, 2004, 2005))
  expect_equal(totals$obs[totals$year == 2002], c(0, 0))
  total_scores <- subset(hind$scores, type == "index" & level == "aggregate" & model == "f")
  total_scores <- total_scores[order(total_scores$horizon), ]
  expect_equal(total_scores$n, c(3, 2))
  expect_equal(total_scores$n_benchmark, c(3, 2))
  total_error <- c(mean(abs(c(0, 8, 12) - 2 * exp(0.2^2 / 2))),
    mean(abs(c(8, 12) - 2 * exp(0.2^2 / 2))))
  expect_equal(total_scores$MAE, total_error)
  expect_equal(total_scores$MASE, total_error / c(14 / 3, 5))
  expect_true(any(hind$scores$type == "index" & hind$scores$level == "age" &
    hind$scores$scale == "log"))
})

test_that("retrospectives need common peels and each model's reference for rho", {
  local_mocked_bindings(update = mock_hindcast_update, tidy_tam = mock_hindcast_tidy,
    check_tam = function(fit, ...) {
      list(is_converged = !.terminal_year(fit) %in% fit$fail_year)
    })
  future::plan(future::sequential)
  f <- hindcast_fixture()
  other <- f
  other$fail_year <- 2005
  retro <- suppressWarnings(fit_retro(f, other = other, folds = 1, progress = FALSE))
  summary <- .retro_summary(retro)
  expect_equal(summary$common_peels, 1)
  expect_equal(summary$table$rho_ssb, c(0, NA_real_))
  invisible(capture.output(expect_no_warning(print(retro))))

  other$fail_year <- 2004
  retro <- suppressWarnings(fit_retro(f, other = other, folds = 1, progress = FALSE))
  summary <- .retro_summary(retro)
  expect_equal(summary$common_peels, 0)
  expect_true(all(is.na(summary$table$rho_ssb)))
  invisible(capture.output(expect_warning(print(retro), "half|50%")))

  reference_only <- fit_retro(f, other = f, folds = 0, progress = FALSE)
  expect_equal(.retro_summary(reference_only)$requested_peels, 0)
  invisible(capture.output(expect_no_warning(print(reference_only))))
})

test_that("hindcast rho uses the same historical peels as a retrospective", {
  local_mocked_bindings(update = mock_hindcast_update, tidy_tam = function(model_list, ...) {
    result <- mock_hindcast_tidy(model_list, ...)
    d <- result$pop$ssb
    terminal <- !d$is_proj & d$year == d$fold
    deviations <- c(`2001` = 0.8, `2002` = 0.1, `2003` = 0.3, `2004` = 0.6, `2005` = 0)
    difference <- ifelse(terminal, deviations[as.character(d$fold)], 0)
    with_estimates <- function(reference, multiplier) {
      d$est <- ifelse(d$is_proj, 1e8, reference * (1 + multiplier * difference))
      d
    }
    result$pop$ssb <- with_estimates(100, 1)
    result$pop$recruitment <- with_estimates(200, -1)
    result$pop$F_bar <- with_estimates(0.2, 2)
    result
  }, check_tam = function(fit, ...) {
    list(is_converged = !.terminal_year(fit) %in% fit$fail_year)
  })
  future::plan(future::sequential)
  f <- hindcast_fixture()
  other <- f
  f$fail_year <- 2001
  other$fail_year <- 2004
  other$obs_pred$index$unit <- "thousand fish"

  hind <- suppressWarnings(fit_hindcast(f, other = other, folds = 4, progress = FALSE))
  retro <- suppressWarnings(fit_retro(f, other = other, folds = 4, progress = FALSE))
  summary <- .retro_summary(hind)
  columns <- c("model", "rho_ssb", "rho_recruitment", "rho_F_bar")
  expected <- .retro_summary(retro)$table[columns]
  expect_equal(summary$common_peels, 2L)
  expect_equal(summary$scored_peels, 0L)
  expect_equal(summary$rho[columns], expected)
  expect_equal(summary$rho$rho_ssb, rep(0.2, 2))
  expect_equal(summary$rho$rho_recruitment, rep(-0.2, 2))
  expect_equal(summary$rho$rho_F_bar, rep(0.4, 2))

  headings <- capture.output(printed <- capture.output(suppressWarnings(print(hind))),
    type = "message")
  expect_lt(match(TRUE, grepl("Retrospectives", headings)),
    match(TRUE, grepl("Survey index forecast skill", headings)))
  expect_true(any(grepl("rho_ssb.*rho_recruitment.*rho_F_bar", printed)))
  expect_true(any(grepl("RMSE", printed)))
  expect_true(any(grepl("MASE", printed)))

  # An unavailable reference affects only that model and quantity.
  hind$pop$F_bar$is_proj[hind$pop$F_bar$model == "other" & hind$pop$F_bar$fold == 2005] <- TRUE
  diagnostics <- hind$fold_diagnostics
  diagnostics$is_converged[diagnostics$is_reference & diagnostics$model == "f"] <- FALSE
  hind$fold_diagnostics <- diagnostics
  rho <- .retro_summary(hind)$rho
  expect_equal(rho$rho_ssb, c(NA_real_, 0.2))
  expect_equal(rho$rho_recruitment, c(NA_real_, -0.2))
  expect_true(all(is.na(rho$rho_F_bar)))
})
