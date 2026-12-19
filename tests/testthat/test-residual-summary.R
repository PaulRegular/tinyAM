test_that("residual sensitivity summarizes each complete draw before taking intervals", {
  fit <- evaluation_fit
  draws <- suppressMessages(sample_tam(fit, method = "mle-mvn", chains = 2L, iter = 3L, seed = 47L))
  original <- tidy_tam(Fit = fit, Gaussian = draws, residual_seed = 12L)
  withr::local_seed(892)
  before <- .Random.seed
  out <- add_residual_summary(fit, draws, interval = .8, residual_seed = 12L)
  expect_identical(.Random.seed, before)
  expect_s3_class(out, "tam_samples")
  expect_null(draws$residual_summary)
  expect_identical(out$states, draws$states)
  after <- tidy_tam(Fit = fit, Gaussian = out, residual_seed = 12L)
  expect_identical(after$obs_pred, original$obs_pred)
  expect_identical(after$process_residuals, original$process_residuals)
  expect_null(original$residual_summary)
  expect_equal(after$residual_summary$est, out$residual_summary$est)

  summary <- out$residual_summary
  expect_true(all(summary$method == "mle-mvn" & summary$interval == .8))
  expect_true(all(is.na(summary$fleet)))
  expect_true(all(is.na(summary$survey[summary$type == "catch"])))
  expect_setequal(summary$statistic, c("mean", "sd", "tail", "lag1"))
  samples <- lapply(0:5, function(i) residuals(fit, draws = draws, residual_seed = 12L,
    iteration = 1 + i %% 3, chain = 1 + i %/% 3))
  # Check both the all-age and the single-age series. Join on year and age so
  # two observed years with a missing intervening year never form a lag pair.
  for (kind in c("catch", "index")) for (a in c(NA, 4)) {
    d <- samples[[1L]]
    keep <- d$type == kind & (is.na(a) | d$age == a) & is.finite(d$residual)
    d <- d[keep, ]
    keys <- data.frame(age = d$age, year = d$year, id = seq_len(nrow(d)))
    pair <- merge(transform(keys, year = year + 1), keys, by = c("age", "year"))
    by_draw <- vapply(samples, function(sample) {
      r <- sample$residual[keep]
      c(mean = mean(r), sd = sd(r), tail = 100 * mean(abs(r) > 2),
        lag1 = cor(r[pair$id.x], r[pair$id.y]))
    }, numeric(4))
    expected <- t(apply(by_draw, 1L, quantile, probs = c(.1, .5, .9)))
    rows <- summary[summary$type == kind & summary$age %in% a, ]
    expect_equal(nrow(rows), 4L)
    expect_true(all(rows$n_draws == 6L))
    expect_equal(rows$n, ifelse(rows$statistic == "lag1", nrow(pair), nrow(d)))
    expect_equal(unname(as.matrix(rows[c("lwr", "est", "upr")])),
      unname(expected[rows$statistic, , drop = FALSE]))
  }

  limited <- add_residual_summary(fit, draws, n = 2L)$residual_summary
  expect_true(all(limited$n_draws == 2L))
  middle <- vapply(samples[c(2, 5)], function(d) mean(d$residual[d$type == "catch"],
    na.rm = TRUE), numeric(1))
  expect_equal(subset(limited, type == "catch" & is.na(age) & statistic == "mean")$est, median(middle))
  expect_error(add_residual_summary(fit, draws, n = 1), "two")
  expect_error(add_residual_summary(fit, draws, interval = 1), "interval")
  expect_error(add_residual_summary(fit, draws, residual_seed = -1L), "seed")
  fit$dat$obs_values[1] <- -1
  expect_error(add_residual_summary(fit, draws), "same fitted model")
})

test_that("summaries separate fleets and surveys and preserve delta zeros and year gaps", {
  data <- sim_cod_obs
  rv <- with(data$index, survey == "RV" & year <= 7)
  data$index$obs[rv & data$index$age == 2] <- c(0, 200, NA, 40, 100, NA, 80)
  data$index$obs[rv & data$index$age == 3] <- c(100, 80, 50, 200, NA, 70, NA)
  dat <- prepare_tam(data, years = 1:7, ages = 2:6,
    F_settings = list(process = "iid", mu_form = ~fleet),
    index_settings = list(q_form = ~survey,
      family = list(RV = delta_lognormal(y50 = 100), Sentinel = lognormal())))
  obj <- RTMB::MakeADFun(function(p) nll_fun(p, dat), make_par(dat), random = "log_f", silent = TRUE)
  par <- obj$env$par
  fit <- structure(list(dat = dat, obj = obj, parameter_values = par, parameter_map = list(),
    opt = list(par = obj$par), rep = obj$report(par)), class = "tam_fit")
  u <- par[obj$env$lrandom()]
  states <- array(rbind(u, u + .03), c(2, 1, length(u)), dimnames = list(NULL, NULL, .state_labels(fit)))
  draws <- .conditional_samples(fit, "mle-mvn", 22L, list(states = states))
  withr::local_seed(35)
  before <- .Random.seed
  summary <- add_residual_summary(fit, draws, residual_seed = 41L)$residual_summary
  expect_identical(.Random.seed, before)
  expect_identical(summary, add_residual_summary(fit, draws, residual_seed = 41L)$residual_summary)
  other <- add_residual_summary(fit, draws, residual_seed = 42L)$residual_summary
  expect_equal(summary$est[summary$type == "catch"], other$est[other$type == "catch"])
  expect_false(identical(summary$est, other$est))
  expect_setequal(summary$fleet[summary$type == "catch"], unique(data$catch$fleet))
  expect_setequal(summary$survey[summary$type == "index"], c("RV", "Sentinel"))
  small <- subset(summary, survey == "RV" & age == 2)
  expect_equal(small$n[small$statistic == "mean"], 5L)
  lag <- subset(summary, survey == "RV" & statistic == "lag1" & age %in% 2:3)
  expect_equal(lag$n[lag$age == 2], 2L)
  expect_true(is.na(lag$est[lag$age == 2]))
  expect_equal(lag$n[lag$age == 3], 3L)
  expect_true(is.finite(lag$est[lag$age == 3]))
})
