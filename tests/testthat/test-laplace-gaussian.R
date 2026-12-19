test_that("Laplace scores agree with exact Gaussian random-intercept gradients", {
  p <- list(mu = 1.2, u = 0, log_sd = log(.65), observed = numeric(3))
  obj <- RTMB::MakeADFun(function(p) {
    -RTMB::dnorm(p$u, 0, exp(p$log_sd), log = TRUE) -
      sum(RTMB::dnorm(p$observed, p$mu + p$u, .4, log = TRUE))
  }, p, random = "u", silent = TRUE)

  # The last two draws have identical observations but different latent states.
  u <- c(.3, -.8, .25, -.5)
  y <- rbind(c(2, 1.2, 1.7), c(.4, .2, .7), c(1, 1.3, .7), c(1, 1.3, .7))
  i <- 0L
  simulate <- function() {
    i <<- i + 1L
    list(u = u[i], observed = y[i, ])
  }
  scores <- .laplace_scores(obj, simulate, length(u))

  # Only the sample mean depends on mu and log_sd. Integrating out u adds
  # its variance to the sampling variance of that mean.
  delta <- p$mu - rowMeans(y)
  v <- exp(2 * p$log_sd)
  w <- .4^2 / ncol(y)
  joint <- cbind((delta + u) / w, 1 - u^2 / v)
  marginal <- cbind(delta / (v + w), v / (v + w) * (1 - delta^2 / (v + w)))
  expect_equal(unname(scores$joint), unname(joint), tolerance = 1e-8)
  expect_equal(unname(scores$marginal), unname(marginal), tolerance = 1e-8)
})

test_that("mapped survey catchability scores match the integrated Gaussian model", {
  dat <- make_test_dat(years = 1984:1989, ages = 2:5,
    N_settings = list(process = "off", init = "exp"),
    R_settings = list(process = "off", mu_form = ~ 1),
    F_settings = list(process = "off", mu_form = ~ 1),
    M_settings = list(process = "off", mu_supplied = ~ I(.3)),
    index_settings = list(q_form = ~ 1 + iid(year, sd = .2), sd_form = ~ 1))
  p <- make_par(dat)
  p$log_sd_index[] <- log(.4)
  random <- dat$q_terms[[1]]$parameter
  frozen <- setdiff(names(p), c("log_q", random))
  map <- lapply(p[frozen], function(x) factor(rep(NA, length(x))))
  obj <- RTMB::MakeADFun(function(p) nll_fun(p, dat), p, random = random, map = map, silent = TRUE)
  fit <- structure(list(dat = dat, obj = obj, parameter_values = obj$env$par,
    parameter_map = map, opt = list(par = obj$par), is_converged = TRUE), class = "tam_fit")

  # With zero year effects the reported predictions are the marginal log means.
  survey <- dat$is_observed & dat$obs_map$type == "index"
  year <- dat$obs_map$year[survey]
  mu <- obj$report(obj$env$par)$log_pred[survey]
  sim <- withr::with_seed(42L, nll_fun(p, dat, simulate = TRUE),
    .rng_kind = "Mersenne-Twister", .rng_normal_kind = "Inversion")
  u <- sim[[random]][match(year, dat$years)]
  delta <- mu - sim$log_obs[survey]
  V <- diag(.4^2, length(year)) + .2^2 * outer(year, year, "==")

  x <- check_laplace(fit, n = 5L, seed = 42L)
  expect_equal(unname(x$joint$scores[1, "log_q"]), sum(delta + u) / .4^2, tolerance = 1e-8)
  expect_equal(unname(x$marginal$scores[1, "log_q"]), sum(solve(V, delta)), tolerance = 1e-8)
})
