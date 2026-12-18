test_that("Stan samples the exact conditional Gaussian distribution of survey year effects", {
  skip_if(getRversion() < "4.5.0")
  skip_if_not_installed("tmbstan", "1.2.1")

  dat <- make_test_dat(years = 1984:1989, ages = 2:5,
    N_settings = list(process = "off", init = "exp"),
    R_settings = list(process = "off", mu_form = ~ 1),
    F_settings = list(process = "off", mu_form = ~ 1),
    M_settings = list(process = "off", mu_supplied = ~ I(.3)),
    index_settings = list(q_form = ~ 1 + iid(year, sd = .2), sd_form = ~ 1))
  p <- make_par(dat)
  p$log_sd_index[] <- log(.4)
  p$log_r0[] <- p$rec_beta[] <- log(2e6)
  p$log_mu_f[] <- log(.2)
  p$log_q[] <- -1
  random <- dat$q_terms[[1]]$parameter
  frozen <- setdiff(names(p), c("log_q", random))
  map <- lapply(p[frozen], function(x) factor(rep(NA, length(x))))
  obj <- RTMB::MakeADFun(function(p) nll_fun(p, dat), p, random = random, map = map, silent = TRUE)

  # Each year is an independent Normal update of a catchability effect.
  survey <- dat$is_observed & dat$obs_map$type == "index"
  year <- dat$obs_map$year[survey]
  residual <- dat$log_obs[survey] - obj$report(obj$env$par)$log_pred[survey]
  variance <- 1 / (.2^-2 + as.numeric(table(year)) / .4^2)
  mu <- variance * as.numeric(rowsum(residual, year)) / .4^2

  obj$fn(obj$par)
  mode <- obj$env$last.par
  fit <- structure(list(dat = dat, obj = obj, parameter_values = mode, parameter_map = map,
    opt = list(par = obj$par), is_converged = TRUE, sdrep = NULL, rep = obj$report(mode)),
    class = "tam_fit")
  fit$pop <- tidy_pop(fit)

  sample_fit <- function() sample_tam(fit, chains = 2L, iter = 400L, warmup = 200L,
    seed = 5721L, refresh = 0)
  withr::local_seed(423)
  before <- .Random.seed
  x <- sample_fit()
  expect_identical(.Random.seed, before)
  expect_s3_class(x, "tam_samples")
  expect_identical(x$fixed, obj$par)
  draws <- as.array(x$stanfit)
  expect_identical(draws, as.array(sample_fit()$stanfit))
  index <- seq_along(mu)
  expect_identical(dimnames(draws)[[3]], c(sprintf("%s[%d]", random, index), "lp__"))

  # Check the joint log density for every draw as well as sample moments.
  u <- matrix(draws[, , index], ncol = length(mu))
  z <- sweep(sweep(u, 2, mu), 2, sqrt(variance), "/")
  expect_lt(max(abs(colMeans(z))), .35)
  expect_lt(max(abs(apply(z, 2, sd) - 1)), .3)
  log_target <- -as.numeric(obj$env$f(mode)) - rowSums(z^2) / 2
  expect_lt(max(abs(as.numeric(draws[, , "lp__"]) - log_target)), 1e-7)

  # Survey catchability has no effect on the population at fixed parameters.
  ssb <- get_ssb(fit)$est
  expect_identical(dim(x$population$ssb), c(200L, 2L, length(ssb)))
  expect_equal(as.numeric(x$population$ssb), rep(ssb, each = 400L))
  expect_equal(get_ssb(x)$est, ssb)
  out <- tidy_tam(x)
  expect_equal(out$obs_pred$index$pred, unname(apply(x$predictions$index, 3, median)))
  expect_equal(out$obs_pred$catch$pred, exp(fit$rep$log_pred[dat$obs_map$type == "catch"]))
  expect_equal(out$pop$total_yield_pred$est, as.numeric(fit$rep$total_yield_pred))
  expect_equal(out$pop$total_index_pred$est, unname(apply(x$predictions$total_index_pred, 3, median)))

  residual <- residuals(fit, method = "mle-mcmc", draws = x, chain = 2, iteration = 5)
  d <- residual[residual$type == "index", ]
  expect_equal(d$quantile_pred, x$predictions$index[5, 2, ])
  expect_equal(d$residual[is.finite(d$residual)],
    with(d, ((log(obs) - log(quantile_pred)) / quantile_sd)[is.finite(residual)]))
  expect_identical(unique(d$quantile_method), "mle-mcmc")
  both <- tidy_tam(Stan = x, Fitted = fit, process_residuals = FALSE)
  paired <- both$obs_pred$index
  paired <- paired[paired$model == "Stan", ]
  meta <- attr(both$obs_pred, "quantile")$Stan
  expect_equal(paired$quantile_pred, x$predictions$index[meta$iteration, meta$chain, ])
  expect_equal(paired$pred, out$obs_pred$index$pred)
  expect_true(all(is.na(paired$std_res)))
})
