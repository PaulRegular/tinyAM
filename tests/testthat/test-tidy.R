testthat::skip_if_not_installed("RTMB")
testthat::skip_if_not(exists("cod_obs"), "cod_obs not available")
testthat::skip_if(is.null(default_fit), "default_fit unavailable")

fit <- default_fit
vals <- as.list(fit$sdrep, "Estimate", report = TRUE)
sds <- as.list(fit$sdrep, "Std. Error", report = TRUE)


## tidy_array ----

test_that("tidy_array errors on non-matrix/array", {
  expect_error(tidy_array(1:3), "`x` must be a matrix or array")
})

test_that("tidy_array requires dimnames by default", {
  m <- matrix(1:4, 2, 2)
  dimnames(m) <- NULL
  expect_error(
    tidy_array(m),
    "All dimensions must have names"
  )
})

test_that("tidy_array works with require_dimnames = FALSE and sets fallback names", {
  m <- matrix(1:4, 2, 2)
  dimnames(m) <- NULL
  out <- tidy_array(m, require_dimnames = FALSE)
  expect_s3_class(out, "data.frame")
  expect_setequal(names(out), c("Var1", "Var2", "x"))
  expect_equal(nrow(out), length(m))
})

test_that("tidy_array respects value_name and converts numeric-like dimnames", {
  m <- matrix(
    1:6,
    nrow = 2,
    dimnames = list(age = c("2", "3"), year = c("2001", "2002", "2003"))
  )
  out <- tidy_array(m, value_name = "val")
  expect_setequal(names(out), c("age", "year", "val"))
  expect_true(is.numeric(out$age))
  expect_true(is.numeric(out$year))
  expect_equal(nrow(out), length(m))
})


test_that("tidy_array handles 3D arrays, converting only numeric-like dims", {
  a <- array(
    1:8,
    dim = c(2, 2, 2),
    dimnames = list(age = c("2", "3"), year = c("2001", "2002"), area = c("N", "S"))
  )
  out <- tidy_array(a)
  expect_equal(nrow(out), length(a))
  expect_setequal(names(out), c("age", "year", "area", "x"))
  expect_true(is.numeric(out$age))
  expect_true(is.numeric(out$year))
  expect_false(is.numeric(out$area))
})


## tidy_est ----

test_that("trans_est applies transform and scale to est/lwr/upr", {
  d <- data.frame(est = log(100), lwr = log(80), upr = log(120))
  out <- trans_est(d, transform = exp, scale = 2)
  expect_equal(out$est, 100 / 2)
  expect_equal(out$lwr, 80 / 2)
  expect_equal(out$upr, 120 / 2)
})

test_that("trans_est respects transform = NULL", {
  d <- data.frame(est = 1, lwr = 0.5, upr = 2)
  out <- trans_est(d, transform = NULL, scale = 10)
  expect_equal(out$est, 0.1)
  expect_equal(out$lwr, 0.05)
  expect_equal(out$upr, 0.2)
})


## tidy_obs_pred ----

test_that("tidy_obs_pred builds residual diagnostics for catch and index", {
  out <- tidy_obs_pred(fit)

  # Structure
  expect_true(is.list(out))
  expect_true(all(c("catch", "index") %in% names(out)))

  # Pred lengths
  expect_equal(nrow(out$catch), nrow(fit$dat$obs$catch))
  expect_equal(nrow(out$index), nrow(fit$dat$obs$index))

  # q recovered by exp
  expect_equal(out$index$q, unname(exp(fit$rep$log_q_obs)))

  # Residuals: NA where obs == 0; otherwise (log(obs) - log(pred)) / sd
  expected_catch_res <- with(out$catch, ifelse(obs == 0, NA_real_, (log(obs) - log(pred)) / sd))
  expected_index_res <- with(out$index, ifelse(obs == 0, NA_real_, (log(obs) - log(pred)) / sd))

  expect_equal(out$catch$std_res, expected_catch_res)
  expect_equal(out$index$std_res, expected_index_res)
  expect_identical(attr(out, "quantile")$method, "mle-mvn")
  expect_identical(fit$obs_pred$catch$quantile_res, out$catch$quantile_res)
  expect_identical(fit$obs_pred$index$quantile_res, out$index$quantile_res)
  expect_false(identical(out$catch$quantile_res, out$catch$std_res))

  retained <- add_residuals(fit, method = "mle-eb")
  stacked <- tidy_tam(model_list = list(sampled = fit, fitted = retained),
    interval = .8, process_residuals = FALSE)$obs_pred
  expect_identical(vapply(attr(stacked, "quantile"), `[[`, character(1), "method"),
    c(sampled = "mle-mvn", fitted = "mle-eb"))
  expect_equal(subset(stacked$catch, model == "sampled")$quantile_res, out$catch$quantile_res)
  fitted <- subset(stacked$catch, model == "fitted")
  expect_identical(fitted$quantile_res, fitted$std_res)
})

test_that("tidy_obs_pred forwards OSA controls and maps included observations", {
  n_observed <- length(fit$dat$observed)
  expected <- seq_len(n_observed) / 10
  local_mocked_bindings(oneStepPredict = function(obj, method, trace, parallel, reverse, discrete, ...) {
    expect_false(identical(obj, fit$obj))
    expect_identical(method, "oneStepGaussianOffMode")
    expect_false(trace)
    expect_identical(parallel, !"stockassessment" %in% loadedNamespaces())
    expect_false(reverse)
    expect_false(discrete)
    data.frame(residual = expected)
  })
  out <- tidy_obs_pred(fit, add_osa_res = TRUE, trace = FALSE, parallel = TRUE, reverse = FALSE)
  expect_true("osa_res" %in% names(out$catch))
  expect_true("osa_res" %in% names(out$index))
  actual <- c(out$catch$osa_res, out$index$osa_res)
  expect_equal(actual[fit$dat$is_observed], expected)
  expect_true(all(is.na(actual[!fit$dat$is_observed])))
  expect_identical(attr(out, "osa")$n_available, n_observed)
  expect_identical(attr(out, "osa")$n_failed, 0L)
})


## tidy_rep ----

test_that("tidy_rep tidies matrices and vectors, and adds is_proj", {
  tr <- tidy_rep(fit)

  expect_type(tr, "list")
  expect_true(length(tr) > 0)

  expect_true(all(c("N", "B", "S", "M", "mu_M", "F", "mu_F", "Z",
    "selectivity", "N_total", "B_total", "S_total", "R") %in% names(tr)))

  # Matrices → data frames with (year, age, est, is_proj)
  expect_s3_class(tr$N, "data.frame")
  expect_true(all(c("year", "age", "est", "is_proj") %in% names(tr$N)))
  expect_equal(nrow(tr$N), length(fit$rep$N)) # row count equals matrix length

  # Vectors (length = #years) → data frames with (year, est, is_proj)
  expect_s3_class(tr$S_total, "data.frame")
  expect_true(all(c("year", "est", "is_proj") %in% names(tr$S_total)))
  expect_false("age" %in% names(tr$S_total))
  expect_equal(nrow(tr$S_total), length(fit$dat$years))

  # is_proj should match the year-level is_proj from the fit
  expect_identical(tr$S_total$is_proj, fit$dat$is_proj)
  expect_true(all(tr$N$is_proj == (tr$N$year %in% fit$dat$years[fit$dat$is_proj])))
})

test_that("tidy_rep accepts list inputs with dat/rep members", {
  minimal <- list(
    dat = list(
      years = fit$dat$years,
      is_proj = fit$dat$is_proj
    ),
    rep = list(
      S_total = fit$rep$S_total,
      N = fit$rep$N
    )
  )

  tr <- tidy_rep(minimal)

  expect_s3_class(tr$S_total, "data.frame")
  expect_equal(tr$S_total$est, unname(fit$rep$S_total))
  expect_identical(tr$S_total$is_proj, fit$dat$is_proj)

  expect_s3_class(tr$N, "data.frame")
  expect_true(all(c("year", "age", "est", "is_proj") %in% names(tr$N)))
})

test_that("tidy_rep validates list structure and metadata", {
  expect_error(
    tidy_rep(list()),
    "must be either",
    class = "rlang_error"
  )

  expect_error(
    tidy_rep(list(dat = list(years = fit$dat$years), rep = list())),
    "must provide `years` and `is_proj`",
    class = "rlang_error"
  )

  expect_error(
    tidy_rep(list(
      dat = list(
        years = fit$dat$years,
        is_proj = fit$dat$is_proj[-1]
      ),
      rep = list(S_total = fit$rep$S_total)
    )),
    "must align",
    class = "rlang_error"
  )
})


## tidy_sdrep ----

test_that("tidy_sdrep extracts, transforms, and renames series", {
  trends <- tidy_sdrep(fit, interval = 0.95)
  expect_true(all(c("S_total", "R", "N_total", "B_total") %in% names(trends)))
  population <- vals[setdiff(names(vals), c("q_link_prediction", "eta_q_increments",
    "production", "production_rate"))]
  population <- population[!startsWith(names(population), "rec_")]
  expect_false(any(startsWith(names(trends), "rec_")))
  expect_true(all(grepl("^log_", names(population))))
  expect_true(all(lengths(population) == length(fit$dat$years)))
  expect_false("q_link_prediction" %in% names(trends))
  expect_length(vals$q_link_prediction, nrow(fit$dat$obs$index))

  # Check one series numerically
  z <- qnorm(0.975)
  d <- data.frame(
    est = exp(vals$log_S_total),
    lwr = exp(vals$log_S_total - z * sds$log_S_total),
    upr = exp(vals$log_S_total + z * sds$log_S_total)
  )
  expect_equal(trends$S_total$year, fit$dat$years)
  expect_equal(trends$S_total$est, d$est)
  expect_equal(trends$S_total$lwr, d$lwr)
  expect_equal(trends$S_total$upr, d$upr)
})


test_that("annual surplus production and its rate retain signed estimates and uncertainty", {
  B <- unname(rowSums(fit$rep$N * fit$rep$W))
  yield <- unname(with(fit$rep, rowSums(N * F / Z * (1 - exp(-Z)) * W_catch)))
  i <- seq_len(length(B) - 1L)
  production <- diff(B) + yield[i]
  expected <- list(production = production, production_rate = production / B[i])
  expect_true(any(production < 0))
  expect_identical(unique(fit$pop$production$unit), "tonnes")
  expect_identical(unique(fit$pop$production_rate$unit), "per year")
  point <- fit
  point$sdrep <- NULL
  estimates <- tidy_pop(point)
  for (nm in names(expected)) {
    d <- fit$pop[[nm]]
    expect_identical(names(fit$rep[[nm]]), as.character(fit$dat$years[i]))
    expect_equal(as.numeric(vals[[nm]]), expected[[nm]])
    expect_identical(d$year, fit$dat$years[i])
    expect_equal(d$est, expected[[nm]])
    expect_equal(d$se, as.numeric(sds[[nm]]))
    expect_true(all(is.finite(d$se) & d$se > 0))
    expect_true(all(d$se_scale == "reported"))
    expect_equal(d$lwr, d$est - qnorm(.975) * d$se)
    expect_equal(d$upr, d$est + qnorm(.975) * d$se)
    expect_equal(estimates[[nm]]$est, expected[[nm]])
    expect_true(all(is.na(estimates[[nm]]$se)))
  }
})

test_that("zero starting biomass leaves only the production rate undefined", {
  dat <- make_test_dat(years = 2001:2002, ages = 2:6, N_settings = list(process = "off"))
  dat$W[1, ] <- 0
  dat$W_plus_input[1, ] <- 0
  par <- make_par(dat)
  objective <- function(p) {
    parameters <- par
    parameters$log_f <- par$log_f * 0 + p$theta
    nll_fun(parameters, dat)
  }
  obj <- RTMB::MakeADFun(objective, list(theta = log(.2)), silent = TRUE)
  sdr <- RTMB::sdreport(obj, par.fixed = obj$par, hessian.fixed = matrix(1, 1, 1))
  r <- obj$report()
  pop <- tidy_sdrep(structure(list(rep = r, sdrep = sdr, dat = dat), class = "tam_fit"))
  expect_equal(pop$production$est, unname(r$B_total[2] + r$total_yield_pred[1]))
  expect_true(is.finite(pop$production$se))
  expect_true(is.na(pop$production_rate$est))
  expect_true(is.na(pop$production_rate$se))
})

## tidy_pop ----

test_that("tidy_pop concatenates tidy_sdrep and tidy_rep without duplicates", {
  out <- tidy_pop(fit)

  # Should include key names from rep and sdrep outputs
  expect_true(all(c("abundance", "biomass", "ssb", "recruitment",
    "N", "B", "S", "M", "mu_M", "F", "mu_F", "Z") %in% names(out)))
  expect_false(any(c("N_total", "B_total", "S_total", "R") %in% names(out)))
  expect_s3_class(out$N, "data.frame")
  expect_true(all(c("year", "age", "est") %in% names(out$N)))

  # No duplicate names
  expect_equal(length(names(out)), length(unique(names(out))))
})


## tidy_par ----

test_that("tidy_par returns nested fixed/random with expected columns", {
  tp <- tidy_par(fit)

  # Top-level structure
  expect_type(tp, "list")
  expect_true(all(c("fixed", "random") %in% names(tp)))

  # Fixed table has core columns
  expect_s3_class(tp$fixed, "data.frame")
  expect_true(all(c("par", "est", "se", "lwr", "upr") %in% names(tp$fixed)))

  # Random names match RTMB random blocks
  expect_setequal(names(tp$random), fit$obj$env$.random)
  # Each random entry is a data.frame with core columns
  for (nm in names(tp$random)) {
    expect_s3_class(tp$random[[nm]], "data.frame")
    expect_true(all(c("par", "est", "se", "lwr", "upr") %in% names(tp$random[[nm]])))
  }
})

test_that("tidy_par applies back-transforms for log_ and logit_ prefixes", {
  tp <- tidy_par(fit)

  # sd_* rows should be positive (exp back-transform from log_sd_*)
  sd_rows <- subset(tp$fixed, grepl("^sd_", par))
  if (nrow(sd_rows)) {
    expect_true(all(is.finite(sd_rows$est)))
    expect_true(all(sd_rows$est > 0))
  }

  # The default F random walk has no correlation parameters.
  expect_false(any(tp$fixed$par %in% c("phi_f", "rho_f")))
})

test_that("tidy_par distinguishes year and age correlation and transforms intervals", {
  p <- list(logit_phi_f = c(year = qlogis(.7)), logit_rho_f = c(age = qlogis(.25)),
            atanh_rho_m = c(age = atanh(-.4)))
  obj <- RTMB::MakeADFun(function(par) {
    ((par$logit_phi_f - p$logit_phi_f)^2 + (par$logit_rho_f - p$logit_rho_f)^2 +
      (par$atanh_rho_m - p$atanh_rho_m)^2) / (2 * .1^2)
  }, p, silent = TRUE)
  x <- structure(list(obj = obj, sdrep = RTMB::sdreport(obj), dat = list()), class = "tam_fit")
  rows <- tidy_par(x)$fixed
  expect_identical(rows$par, c("phi_f", "rho_f", "rho_m"))
  expect_identical(rows$coef, c("year", "age", "age"))
  expect_identical(rows$se_scale, c("logit", "logit", "atanh"))
  expect_equal(rows$est, c(.7, .25, -.4))
  z <- qnorm(.975) * .1
  for (step in c(-z, z)) {
    endpoint <- unname(unlist(p)) + step
    expected <- c(plogis(endpoint[1:2]), tanh(endpoint[3]))
    expect_equal(if (step < 0) rows$lwr else rows$upr, expected)
  }
})

test_that("tidy_par preserves coefficient names for named vectors and dims for matrices", {
  tp <- tidy_par(fit)

  # Named vectors like q → expect coef column present and not all NA
  q_rows <- subset(tp$fixed, par == "q")
  if (nrow(q_rows)) {
    expect_true("coef" %in% names(q_rows))
    expect_true(any(!is.na(q_rows$coef)))
  }

  # Matrix random effect (e.g., log_f) → expect year & age columns present
  if ("log_f" %in% names(tp$random)) {
    df <- tp$random$log_f
    expect_true(all(c("year", "age") %in% names(df)))
    # row count equals number of cells in the reported F matrix
    expect_equal(nrow(df), length(fit$rep$F))
  }
})


## stack_list ----

test_that("stack_list adds label column first and type.converts labels", {
  x <- list(
    `2023` = data.frame(age = 2:4, rho = seq_len(3)),
    `2024` = data.frame(age = 2:4, rho = seq_len(3) * 10)
  )

  out <- stack_list(x, label = "retro", label_type = "auto")
  expect_identical(names(out), c("retro", "age", "rho"))
  expect_true(is.numeric(out$retro))
  expect_equal(out$retro, rep(c(2023, 2024), each = 3))
})

test_that("stack_list supports explicit label_type coercions", {
  x <- list(A = data.frame(metric = "N"), B = data.frame(metric = "N"))

  expect_true(is.character(stack_list(x, label_type = "character")$model))
  expect_true(is.factor(stack_list(x, label_type = "factor")$model))
  expect_equal(stack_list(x, label_type = "numeric")$model, c(NA_real_, NA_real_))
})

test_that("stack_list works with unnamed lists using positional ids", {
  x <- list(data.frame(age = 1:2), data.frame(age = 3:4))

  out <- stack_list(x, label = "scenario")
  expect_identical(unique(out$scenario), 1:2)
  expect_identical(out$age, 1:4)
})

test_that("stack_list fills missing columns with NA", {
  x <- list(
    A = data.frame(metric = "catch", value = 1),
    B = data.frame(metric = "catch", value = 2, extra = "x")
  )

  out <- stack_list(x)
  expect_true("extra" %in% names(out))
  expect_true(all(is.na(out$extra[out$model == "A"])))
  expect_identical(out$extra[out$model == "B"], "x")
})


## stack_nested ----

test_that("stack_nested adds id column first and type.converts labels (label_type = 'auto')", {
  x <- list(
    `2023` = list(
      ssb = data.frame(year = 1:2, est = 1:2),
      N = data.frame(year = 1:2, age = 2:3, est = 5:6)
    ),
    `2024` = list(
      ssb = data.frame(year = 1:2, est = 11:12),
      N = data.frame(year = 1:2, age = 2:3, est = 15:16)
    )
  )
  out <- stack_nested(x, label = "retro_year", label_type = "auto")

  # id column exists, is first, and numeric (coerced)
  expect_true("retro_year" %in% names(out$ssb))
  expect_identical(names(out$ssb)[1], "retro_year")
  expect_type(out$ssb$retro_year, "integer") # type.convert made it numeric
  expect_equal(sort(unique(out$ssb$retro_year)), c(2023, 2024))
})

test_that("stack_nested label_type = 'character' keeps labels as character", {
  x <- list(`A` = list(ssb = data.frame(est = 1)), `B` = list(ssb = data.frame(est = 2)))
  out <- stack_nested(x, label = "sim", label_type = "character")

  expect_true("sim" %in% names(out$ssb))
  expect_type(out$ssb$sim, "character")
  expect_equal(sort(unique(out$ssb$sim)), c("A", "B"))
})

test_that("stack_nested label_type = 'factor' coerces to factor", {
  x <- list(`one` = list(ssb = data.frame(est = 1)), `two` = list(ssb = data.frame(est = 2)))
  out <- stack_nested(x, label = "grp", label_type = "factor")

  expect_true(is.factor(out$ssb$grp))
  expect_equal(levels(out$ssb$grp), c("one", "two"))
})

test_that("stack_nested label_type = 'numeric' coerces to numeric (with NA for non-numeric)", {
  x <- list(`2020` = list(ssb = data.frame(est = 1)), `abc` = list(ssb = data.frame(est = 2)))
  out <- stack_nested(x, label = "run", label_type = "numeric")

  expect_true(is.numeric(out$ssb$run))
  # first label converts to number, second becomes NA
  expect_true(all(is.na(out$ssb$run) | out$ssb$run == 2020))
})

test_that("stack_nested stacks all subtables across outer list", {
  x <- list(
    A = list(
      ssb = data.frame(year = 1:2, est = 1:2),
      N = data.frame(year = 1:2, age = 2:3, est = 5:6)
    ),
    B = list(ssb = data.frame(year = 1:2, est = 11:12)) # 'N' missing here
  )
  out <- stack_nested(x, label = "model")
  expect_true("ssb" %in% names(out))
  expect_true("N" %in% names(out)) # retained for that model even if missing in others
})


## tidy_tam ----

fit_2024 <- evaluation_fit
fit_2023 <- one_peel$fits[[1]][["2023"]]

test_that("tidy_tam: single model via ... adds no label column", {
  out <- tidy_tam(fit) # default label = 'model'
  expect_null(attr(out, "label", exact = TRUE))
  expect_false("model" %in% names(out$obs_pred$catch))
  expect_false("model" %in% names(out$obs_pred$index))
  expect_false("model" %in% names(out$pop$N))
  expect_false("model" %in% names(out$pop$ssb))
})

test_that("tidy_tam labels each model and preserves rows over differing year ranges", {
  out <- tidy_tam(fit_2023, fit_2024) # label = 'model'
  expect_identical(attr(out, "label", exact = TRUE), "model")
  # obs_pred
  expect_true("model" %in% names(out$obs_pred$catch))
  expect_identical(names(out$obs_pred$catch)[1], "model")
  expect_equal(sort(unique(out$obs_pred$catch$model)), c("fit_2023", "fit_2024"))
  # pop
  expect_true("model" %in% names(out$pop$N))
  expect_identical(names(out$pop$N)[1], "model")
  expect_equal(sort(unique(out$pop$N$model)), c("fit_2023", "fit_2024"))
  expect_true(all(vapply(out$obs_pred, is.data.frame, logical(1))))
  expect_true(all(vapply(out$pop, is.data.frame, logical(1))))
  for (name in c("fit_2023", "fit_2024")) {
    source <- if (name == "fit_2023") fit_2023 else fit_2024
    expect_equal(out$pop$ssb$year[out$pop$ssb$model == name], source$pop$ssb$year)
    expect_equal(out$pop$ssb$est[out$pop$ssb$model == name], source$pop$ssb$est)
    expect_equal(out$obs_pred$catch$obs[out$obs_pred$catch$model == name], source$obs_pred$catch$obs)
  }
})

test_that("tidy_tam: model_list must be named; names are used as labels (even length 1) and numeric-like names are coerced", {
  # Unnamed -> error
  expect_error(tidy_tam(model_list = list(fit_2024)))

  # Named (length 1) -> label present and equals the name, first column, numeric conversion
  out1 <- tidy_tam(model_list = list(`2024` = fit_2024))
  expect_identical(attr(out1, "label", exact = TRUE), "model")
  expect_true("model" %in% names(out1$pop$N))
  expect_identical(names(out1$pop$N)[1], "model")
  expect_type(out1$pop$N$model, "integer") # type.convert coerced it
  expect_equal(unique(out1$pop$N$model), 2024)

  # Named (length >1) -> labels in order of names
  out2 <- tidy_tam(model_list = list(`2023` = fit_2023, `2024` = fit_2024))
  expect_identical(attr(out2, "label", exact = TRUE), "model")
  expect_true("model" %in% names(out2$obs_pred$catch))
  expect_equal(sort(unique(out2$obs_pred$catch$model)), c(2023, 2024))
  expect_type(out2$obs_pred$catch$model, "integer")
})

test_that("tidy_tam: custom label name is respected across obs_pred and pop", {
  out <- tidy_tam(fit_2024, fit_2023, label = "fold")
  expect_true("fold" %in% names(out$obs_pred$index))
  expect_identical(names(out$obs_pred$index)[1], "fold")
  expect_true("fold" %in% names(out$pop$ssb))
  expect_identical(names(out$pop$ssb)[1], "fold")
  expect_equal(sort(unique(out$pop$ssb$fold)), c("fit_2023", "fit_2024"))
})

test_that("tidy_tam rejects inputs that are not TAM fits", {
  fake <- list(bad = list(not = "a fit"))
  expect_error(tidy_tam(model_list = fake), "tam_fit")
})

test_that("tidy_tam: outputs are lists of data.frames and preserve is_proj", {
  out <- tidy_tam(fit_2024)
  # structure
  expect_true(is.list(out$obs_pred) && is.list(out$pop))
  expect_true(all(vapply(out$obs_pred, is.data.frame, logical(1))))
  expect_true(all(vapply(out$pop, is.data.frame, logical(1))))
  # is_proj presence (comes from tidy_* internals)
  expect_true("is_proj" %in% names(out$obs_pred$catch))
  expect_true("is_proj" %in% names(out$pop$ssb))
  expect_type(out$obs_pred$catch$is_proj, "logical")
  expect_type(out$pop$ssb$is_proj, "logical")
})

test_that("tidy_tam recomputes cached tables when interval differs", {
  out <- tidy_tam(fit_2024, interval = 0.80)
  expect_true(all(c("est", "lwr", "upr") %in% names(out$pop$ssb)))

  pop_80 <- tidy_pop(fit_2024, interval = 0.80)
  expect_equal(out$pop$ssb$lwr, pop_80$ssb$lwr)
  expect_equal(out$pop$ssb$upr, pop_80$ssb$upr)

  par_80 <- tidy_par(fit_2024, interval = 0.80)
  expect_equal(out$fixed_par$lwr, par_80$fixed$lwr)
  expect_equal(out$fixed_par$upr, par_80$fixed$upr)
  expect_equal(out$random_par$log_f$lwr, par_80$random$log_f$lwr)
  expect_equal(out$random_par$log_f$upr, par_80$random$log_f$upr)
})

test_that("tidy_tam informs when cached intervals differ across models", {
  fit_a <- fit_2023
  fit_b <- fit_2024

  fit_a$pop <- tidy_pop(fit_a, interval = 0.90)
  par_a <- tidy_par(fit_a, interval = 0.90)
  fit_a$fixed_par <- par_a$fixed
  fit_a$random_par <- par_a$random

  fit_b$pop <- tidy_pop(fit_b, interval = 0.95)
  par_b <- tidy_par(fit_b, interval = 0.95)
  fit_b$fixed_par <- par_b$fixed
  fit_b$random_par <- par_b$random

  expect_message(
    tidy_tam(fit_a, fit_b, interval = 0.80),
    "tidy_tam detected cached summaries built with different intervals"
  )
})

test_that("tidy_tam: includes fixed_par and random_par with correct structure and labeling", {
  out <- tidy_tam(fit_2023, fit_2024)

  # Ensure the new elements exist
  expect_true(all(c("fixed_par", "random_par") %in% names(out)))

  # fixed_par should be a data.frame
  expect_s3_class(out$fixed_par, "data.frame")
  expect_true(all(c("par", "est", "se", "lwr", "upr") %in% names(out$fixed_par)))

  # random_par should be a list of data.frames
  expect_type(out$random_par, "list")
  expect_true(all(vapply(out$random_par, is.data.frame, logical(1))))

  # Label column consistency
  expect_true("model" %in% names(out$fixed_par))
  expect_identical(names(out$fixed_par)[1], "model")

  # Each random block should include the label as well
  expect_true(all(vapply(out$random_par, function(df) "model" %in% names(df), logical(1))))

  # Model labels should match expected values
  expect_equal(sort(unique(out$fixed_par$model)), c("fit_2023", "fit_2024"))

  # Key parameter names should appear
  expect_true(any(grepl("sd_*", out$fixed_par$par)))
  expect_true(any(grepl("q", out$fixed_par$par)))

  # Each random block should contain numeric estimates
  expect_true(all(vapply(out$random_par, function(df) is.numeric(df$est), logical(1))))
})

test_that("tidy_tam: single model returns fixed_par and random_par without label column", {
  out <- tidy_tam(fit_2024)
  expect_true(is.data.frame(out$fixed_par))
  expect_false("model" %in% names(out$fixed_par))
  expect_true(is.list(out$random_par))
  expect_true(all(vapply(out$random_par, is.data.frame, logical(1))))
})

test_that("tidy_tam preserves precomputed diagnostics (e.g., OSA residuals)", {
  fit_with_osa <- fit
  fit_with_osa$obs_pred$catch$osa_res <- seq_len(nrow(fit_with_osa$obs_pred$catch))
  fit_with_osa$obs_pred$index$osa_res <- seq_len(nrow(fit_with_osa$obs_pred$index))

  single <- tidy_tam(fit_with_osa)
  expect_true("osa_res" %in% names(single$obs_pred$catch))
  expect_identical(single$obs_pred$catch$osa_res, seq_len(nrow(fit_with_osa$obs_pred$catch)))

  stacked <- tidy_tam(fit_with_osa, fit)
  expect_true("osa_res" %in% names(stacked$obs_pred$catch))
  expect_identical(
    stacked$obs_pred$catch$osa_res[stacked$obs_pred$catch$model == "fit_with_osa"],
    seq_len(nrow(fit_with_osa$obs_pred$catch))
  )
  expect_true(all(is.na(stacked$obs_pred$catch$osa_res[stacked$obs_pred$catch$model == "fit"])))
})

test_that("tidy_tam accepts a tam_ref without an optimizer", {
  summaries <- tidy_par(fit_2024)
  reference <- list(
    obs_pred = fit_2024$obs_pred,
    pop = tidy_pop(fit_2024),
    fixed_par = summaries$fixed,
    random_par = summaries$random,
    comparison_scales = c(ssb = 1e-3)
  )
  class(reference) <- c("tam_ref", "list")

    reference$pop$ssb$unit <- "thousand tonnes"

  tabs <- tidy_tam(model_list = list(Assessment = reference, tinyAM = fit_2024))

  expect_equal(
    tabs$pop$ssb$est[tabs$pop$ssb$model == "Assessment"],
    reference$pop$ssb$est
  )
  expect_equal(
    tabs$pop$ssb$est[tabs$pop$ssb$model == "tinyAM"],
    tidy_pop(fit_2024)$ssb$est * 1e-3
  )
    expect_equal(tabs$pop$ssb$se[tabs$pop$ssb$model == "tinyAM"],
      tidy_pop(fit_2024)$ssb$se)
})

test_that("covariate displays retain native units, unsampled years and forecast states", {
  data <- cod_obs
  data$pop_covariates$temp <- data$pop_covariates$year - 1990
  data$pop_covariates$temp_sd <- 2
  dat <- prepare_tam(data, years = 1986:1995, ages = 2:6,
    covariate_settings = list(capelin = list(process = "rw", process_scale = "log"),
      temp = list(process = "iid")),
    proj_settings = list(n_proj = 1))
  par <- make_par(dat)
  obj <- RTMB::MakeADFun(function(p) nll_fun(p, dat), par, silent = TRUE)
  fit <- structure(list(dat = dat, rep = obj$report()), class = "tam_fit")
  tabs <- tidy_covariates(fit)
  d <- subset(tabs, covariate == "capelin")
  identity <- subset(tabs, covariate == "temp")
  z <- stats::qnorm(.975)
  expect_equal(identity$obs_lwr, identity$obs - z * identity$obs_sd)
  expect_equal(identity$obs_upr, identity$obs + z * identity$obs_sd)
  expect_equal(d$obs_lwr, d$obs * exp(-z * d$obs_sd / d$obs))
  expect_equal(d$obs_upr, d$obs * exp(z * d$obs_sd / d$obs))
  expect_equal(d$year, dat$years)
  expect_equal(d$est, unname(exp(fit$rep$covariate_state[, "capelin"])))
  expect_equal(d$measurement_residual, (log(d$obs) - log(d$est)) / dat$covariates$capelin$se)
  expect_true(all(is.na(d$lwr)))
  expect_true(is.na(tail(d$obs, 1)))
  expect_false("covariate_state" %in% names(tidy_rep(fit)))
  expect_error(residuals(fit, type = "osa"), "covariate and fish observations")
  trace <- plotly::plotly_build(plot_covariate(d, "capelin"))$x$data
  expect_equal(vapply(trace, `[[`, character(1), "name"), c("Fitted trajectory", "Observed"))
  obs <- d[is.finite(d$obs), ]
  expect_equal(as.numeric(trace[[2L]]$error_y$array), obs$obs_upr - obs$obs)
  expect_equal(as.numeric(trace[[2L]]$error_y$arrayminus), obs$obs - obs$obs_lwr)
})
