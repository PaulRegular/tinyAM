test_that("conditional predictions preserve fleet and survey keys and sum within each draw", {
  data <- sim_cod_obs
  data$catch$obs[data$catch$fleet == "Trawl" & data$catch$age == 2] <- 0
  data$index <- subset(data$index, survey == "RV" | (year != 3 & age != 4))
  data$index$obs[data$index$year == 2 & data$index$age == 2] <- NA
  dat <- prepare_tam(data, years = 1:5, ages = 2:6,
    F_settings = list(process = "iid", mu_form = ~fleet,
      age_breaks = list(Gillnet = NULL, Longline = NULL, Trawl = 3:7)),
    index_settings = list(q_form = ~survey))
  obj <- RTMB::MakeADFun(function(p) nll_fun(p, dat), make_par(dat), random = "log_f", silent = TRUE)
  mode <- obj$env$par
  fit <- list(dat = dat, obj = obj, parameter_values = mode, parameter_map = list(),
    opt = list(par = obj$par))
  random <- obj$env$lrandom()
  states <- array(0, c(2, 2, sum(random)))
  for (i in 1:2) for (j in 1:2) {
    states[i, j, ] <- mode[random] + sin(seq_len(sum(random)) * i + j)
  }
  out <- .sample_reports(fit, states)
  p <- out$predictions
  keys <- out$prediction_metadata
  expect_identical(keys$catch$fleet, dat$obs$catch$fleet)
  expect_identical(keys$index$survey, dat$obs$index$survey)
  expect_true(any(keys$catch$is_structural))
  expect_true(all(p$catch[, , keys$catch$is_structural] == 0))
  expect_true(anyNA(keys$index$obs))
  expect_true(all(is.finite(p$index)))
  expect_equal(nrow(keys$total_index_pred), 9)
  expect_equal(unique(keys$total_yield_pred_by_fleet$unit), "tonnes")
  expect_false(any(c("pred", "total_yield_pred") %in% names(obj$env$ADreportIndex())))

  mode[random] <- states[2, 1, ]
  reference <- obj$report(mode)
  for (name in c("catch", "index")) {
    rows <- dat$obs_map$type == name
    expect_equal(p[[name]][2, 1, ], unname(exp(reference$log_pred[rows])))
    expect_identical(keys[[name]]$is_observed, dat$obs_map$is_observed[rows])
  }
  expect_equal(p$total_yield_pred[2, 1, ], unname(reference$total_yield_pred))
  fleet <- keys$total_yield_pred_by_fleet
  totals <- apply(reference$yield_pred_by_fleet, c(1, 3), sum)
  expect_equal(p$total_yield_pred_by_fleet[2, 1, ],
    unname(totals[cbind(as.character(fleet$year), as.character(fleet$fleet))]))
  survey <- keys$total_index_pred
  expected <- vapply(seq_len(nrow(survey)), function(i) {
    rows <- keys$index$year == survey$year[i] & keys$index$survey == survey$survey[i]
    sum(p$index[2, 1, rows])
  }, numeric(1))
  expect_equal(p$total_index_pred[2, 1, ], expected)

  fit$dat$W[1, ] <- 0
  fit$dat$W_plus_input[1, ] <- 0
  rates <- .sample_reports(fit, states)$population$production_rate
  expect_true(all(is.na(rates[, , 1])))
  expect_true(all(is.finite(rates[, , -1])))
  expect_true(is.na(.draw_summary(rates, .95)$est[1]))
})
