test_that("the conditional target holds fixed parameters and evaluates the original likelihood", {
  fit <- evaluation_fit
  state <- fit$obj$env$lrandom()
  original <- fit$obj$env$last.par.best
  obj <- .conditional_objective(fit)
  expect_equal(obj$par, fit$parameter_values[state])
  expect_length(obj$env$random, 0L)
  shifted <- fit$parameter_values
  shifted[state] <- shifted[state] + .01 * sin(seq_len(sum(state)))
  par <- fit$obj$env$parList(par = shifted)
  expect_equal(obj$fn(shifted[state]), as.numeric(nll_fun(par, fit$dat)), tolerance = 1e-9)
  expect_identical(fit$obj$env$last.par.best, original)
  fit$opt$par[1] <- fit$opt$par[1] + .1
  expect_error(.conditional_objective(fit), "differ")
})

test_that("conditional annual draws preserve chain order, biological units and intervals", {
  fit <- evaluation_fit
  obj <- .conditional_objective(fit)
  u <- obj$par
  blocks <- split(seq_along(u), factor(names(u), levels = unique(names(u))))
  labels <- unlist(lapply(names(blocks), function(k) {
    if (length(blocks[[k]]) == 1L) k else paste0(k, "[", seq_along(blocks[[k]]), "]")
  }))
  draws <- array(0, c(2, 2, length(u) + 1L), dimnames = list(
    iterations = NULL, chains = c("chain:1", "chain:2"), parameters = c(labels, "lp__")))
  for (i in 1:2) for (j in 1:2) draws[i, j, seq_along(u)] <- u + .01 * (i + 2 * j - 3)
  x <- .sample_reports(fit, .stan_states(draws, .state_labels(fit)))$population
  expect_identical(dimnames(x$ssb)$year, as.character(fit$dat$years))
  report <- obj$report(draws[1, 2, seq_along(u)])
  expected <- c(.population_summary_names, F_bar = "F_bar", M_bar = "M_bar",
    production = "production", production_rate = "production_rate")
  expect_identical(dimnames(x$production)$year, as.character(head(fit$dat$years, -1)))
  for (name in names(expected)) {
    expect_equal(unname(x[[expected[[name]]]][1, 2, ]), as.numeric(report[[name]]))
  }
  metadata <- lapply(fit$pop[names(x)], function(tab) {
    tab[intersect(names(tab), c("year", "unit", "is_proj", "timing", "spawn_time"))]
  })
  sample <- structure(list(population = x, metadata = metadata), class = "tam_samples")
  tab <- get_ssb(sample, interval = .8)
  expect_equal(tab$est, unname(apply(x$ssb, 3, median)))
  expect_equal(tab$se, unname(apply(x$ssb, 3, sd)))
  expect_true(all(tab$se_scale == "reported"))
  expect_equal(c(tab$lwr[1], tab$upr[1]), quantile(x$ssb[, , 1], c(.1, .9), names = FALSE))
  expect_identical(tab$unit, fit$pop$ssb$unit)
  expect_identical(tab$timing, fit$pop$ssb$timing)
  both <- get_ssb(Fitted = fit, Conditional = sample)
  expect_identical(unique(both$model), c("Fitted", "Conditional"))
  expect_equal(both, get_ssb(model_list = list(Fitted = fit, Conditional = sample)))
  expect_error(get_f(sample), "annual")
  only <- tidy_tam(sample, interval = .8)
  expect_identical(names(only), "pop")
  expect_equal(only$pop$ssb, tab)
  expect_error(vis_tam(sample), "fitted model")
  expect_error(tidy_tam(sample, interval = 1), "interval")

  # Draws can precede a fit without changing the ordering of its other tables.
  inputs <- list(Conditional = sample, Fitted = fit)
  out <- tidy_tam(model_list = inputs, interval = .8)
  getters <- list(abundance = get_abundance, biomass = get_biomass, ssb = get_ssb,
    recruitment = get_recruitment, F_bar = get_fbar, M_bar = get_mbar)
  for (name in names(getters)) {
    d <- out$pop[[name]]
    expect_equal(d, getters[[name]](model_list = inputs, interval = .8))
    expect_identical(unique(d$interval_type), c("conditional credible", "confidence"))
    expect_equal(d$est[d$model == "Conditional"], unname(apply(x[[name]], 3L, median)))
  }
  for (d in list(out$obs_pred$catch, out$pop$N, out$patterns$population, out$fixed_par,
    out$process_residuals$status)) {
    expect_identical(unique(as.character(d$model)), "Fitted")
  }
  expect_identical(sample$population, x)
  expect_false("interval_type" %in% names(fit$pop$ssb))

  sample$metadata$ssb$unit <- "tonnes"
  ref <- structure(list(pop = list(ssb = fit$pop$ssb),
    comparison_scales = c(ssb = 1e-3)), class = "tam_ref")
  ref$pop$ssb$unit <- "thousand tonnes"
  converted <- get_ssb(ref, sample)
  expect_identical(unique(converted$interval_type), c("as supplied", "conditional credible"))
  expect_equal(converted$se[converted$model == "sample"], tab$se / 1000)
  dimnames(draws)[[3L]] <- rev(dimnames(draws)[[3L]])
  expect_error(.stan_states(draws, .state_labels(fit)), "columns")
})

test_that("sampler validates settings and model support before requiring Stan", {
  fit <- evaluation_fit
  expect_error(sample_tam(list()), "tam_fit")
  expect_error(sample_tam(N_dev), "historical")
  expect_error(sample_tam(fit, chains = 0), "chain")
  expect_error(sample_tam(fit, iter = 3.5), "integer")
  expect_error(sample_tam(fit, iter = 20, warmup = 19), "warmup")
  expect_error(sample_tam(fit, seed = -1), "seed")
  expect_error(sample_tam(fit, refresh = NA), "refresh")
  expect_error(sample_tam(fit, control = list(.95)), "named")
  fit$is_converged <- FALSE
  expect_error(sample_tam(fit), "convergence")
  fit$obj <- list(env = list(.random = NULL))
  expect_error(sample_tam(fit), "no random effects")
})
