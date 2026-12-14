test_that("dashboard criteria compare only identical likelihood observations", {
  base <- default_fit
  base$is_converged <- TRUE
  rows <- rev(seq_len(nrow(base$dat$obs_map)))
  reordered <- base
  reordered$dat$obs_map <- base$dat$obs_map[rows, ]
  reordered$dat$obs_values <- base$dat$obs_values[rows]
  reordered$dat$is_observed <- base$dat$is_observed[rows]
  reordered$opt$objective <- base$opt$objective + 2

  changed <- base
  i <- which(base$dat$is_observed)[1L]
  changed$dat$obs_values[i] <- base$dat$obs_values[i] + 1
  changed_alternative <- changed
  changed_alternative$opt$objective <- base$opt$objective + 4
  units <- base
  units$dat$obs_map$unit <- "different units"
  times <- base
  times$dat$obs_map$samp_time[i] <- ifelse(is.na(base$dat$obs_map$samp_time[i]),
    0.25, base$dat$obs_map$samp_time[i] + 0.25)
  covariate <- base
  covariate$dat$covariates$temperature <- list(obs = seq_along(base$dat$years),
    obs_sd = rep(0.4, length(base$dat$years)), process_scale = "identity")
  other_sd <- covariate
  other_sd$dat$covariates$temperature$obs_sd[1L] <- 0.5
  reference <- structure(list(), class = "tam_ref")

  computed <- numeric()
  local_mocked_bindings(.caic_fit = function(fit) {
    computed <<- c(computed, fit$opt$objective)
    data.frame(logLik = -10, n_random = 3L, EDF = 5, cAIC = 40 - fit$opt$objective)
  })
  comparison <- .dashboard_information_criteria(list(Base = base, Reordered = reordered,
    Changed = changed, ChangedAlternative = changed_alternative, Units = units,
    Times = times, Covariate = covariate, OtherSD = other_sd, Official = reference))
  expect_length(comparison$groups, 2L)
  expect_setequal(comparison$unmatched, c("Units", "Times", "Covariate", "OtherSD"))
  expect_identical(comparison$references, "Official")
  expect_equal(computed, c(base$opt$objective, reordered$opt$objective,
    changed$opt$objective, changed_alternative$opt$objective))

  table <- comparison$groups[[1L]]$table
  expect_identical(table$model, c("Reordered", "Base"))
  expect_identical(comparison$groups[[2L]]$table$model, c("ChangedAlternative", "Changed"))
  expect_equal(table$observations, rep(sum(base$dat$is_observed), 2L))
  expect_equal(table$marginal_nll, rev(computed[1:2]))
  expect_equal(table$AIC, rev(2 * (computed[1:2] + length(base$opt$par))))
  expect_equal(table$conditional_nll, c(10, 10))
  expect_equal(table$random, c(3L, 3L))
  expect_equal(table$edf, c(5, 5))
  expect_equal(table$delta_cAIC, c(0, 2))
})

test_that("bad fits and cAIC warnings leave other information criteria available", {
  fit <- default_fit
  fit$is_converged <- TRUE
  singular <- failed <- fit
  singular$test_bad_hessian <- TRUE
  failed$is_converged <- FALSE
  local_mocked_bindings(.caic_fit = function(fit) {
    if (isTRUE(fit$test_bad_hessian)) cli::cli_abort("Joint Hessian is singular.")
    cli::cli_warn("Numerically sensitive cAIC.")
    data.frame(logLik = -10, n_random = 3L, EDF = 5, cAIC = 30)
  })

  expect_no_warning(comparison <- .dashboard_information_criteria(list(
    Singular = singular, Fit = fit, Failed = failed)))
  group <- comparison$groups[[1L]]
  expect_identical(group$table$model, c("Fit", "Singular", "Failed"))
  expect_true(all(is.finite(group$table$AIC[1:2])))
  expect_equal(group$table$cAIC, c(30, NA, NA))
  expect_equal(group$table$random[2L], sum(singular$obj$env$lrandom()))
  expect_true(all(is.na(group$table$delta_cAIC)))
  expect_match(paste(group$notes$Singular, collapse = " "), "Joint Hessian is singular", fixed = TRUE)
  expect_match(paste(group$notes$Fit, collapse = " "), "Numerically sensitive cAIC", fixed = TRUE)
  expect_match(group$notes$Failed, "Numerical convergence checks did not pass", fixed = TRUE)

  missing_mode <- singular
  missing_mode$parameter_values <- NULL
  expect_true(is.na(.dashboard_criteria_fit(missing_mode, "Incomplete", 0L)$row$random))
})
