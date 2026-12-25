test_that("annual summaries use all draws while preserving complete paths across chains", {
  values <- array(1:36, dim = c(6, 2, 3))
  draws <- structure(list(population = list(ssb = values),
    metadata = list(ssb = data.frame(year = 2001:2003, unit = "kg"))), class = "tam_samples")
  withr::local_seed(14)
  before <- .Random.seed
  p <- plot_draws(draws, n = 3, interval = .8)
  expect_s3_class(p, "plotly")
  widget <- plotly::plotly_build(p)$x
  expect_identical(.Random.seed, before)
  expect_identical(widget$layout$yaxis$title, "SSB (kg)")
  layers <- widget$data
  expect_identical(vapply(layers, `[[`, "", "name"),
    c("80% interval", "Trajectories", "Median"))
  expect_match(layers[[3]]$text[[1]], "80% conditional credible interval [", fixed = TRUE)
  q <- apply(values, 3, quantile, c(.1, .9))
  expect_equal(as.numeric(layers[[1]]$y), c(q[1, ], rev(q[2, ])))
  expect_equal(as.numeric(layers[[3]]$y), apply(values, 3, median))
  paths <- layers[[2]]
  expect_equal(as.numeric(paths$y), c(3, 15, 27, NA, 7, 19, 31, NA, 11, 23, 35))
  expect_equal(as.character(paths$text[c(1, 5, 9)]),
    c("Chain 1 draw 3", "Chain 2 draw 1", "Chain 2 draw 5"))
})

test_that("simulation trajectories retain their year and replicate after reordering", {
  sims <- sim_tam(evaluation_fit, n = 3, par_uncertainty = "fixed", seed = 74, progress = FALSE)
  tab <- sims$S_total
  sims$S_total <- tab[order(-tab$year, tab$sim), ]
  layers <- plotly::plotly_build(plot_draws(sims))$x$data
  expect_identical(layers[[1]]$name, "95% interval")
  expect_match(layers[[3]]$text[[1]], "95% simulation interval [", fixed = TRUE)
  expect_equal(as.numeric(layers[[2]]$y[seq_along(unique(tab$year))]), tab$est[tab$sim == 1])
  expect_equal(as.numeric(layers[[3]]$y), as.numeric(tapply(tab$est, tab$year, median)))
  production <- plotly::plotly_build(plot_draws(sims, variable = "production"))$x
  expect_null(production$layout$updatemenus)
  expect_equal(as.numeric(production$data[[3]]$y),
    as.numeric(with(sims$production, tapply(est, year, median))))
  sims$S_total <- tab[-1, ]
  expect_error(plot_draws(sims), "every year")
  expect_error(plot_draws(sims, n = 1.5), "positive integer")
  expect_error(plot_draws(sims, interval = 1), "interval")
  expect_error(plot_draws(sims, variable = "N"), "variable")
  expect_error(plot_draws(evaluation_fit), "sim_tam")
})

test_that("annual interval details respect custom hover text and supplied reference limits", {
  d <- data.frame(year = 2022:2023, est = c(1, 2), lwr = c(0, 1), upr = c(2, 3),
    unit = "kg", interval_type = "as supplied")
  line <- function(...) {
    traces <- plotly::plotly_build(plot_trend(d, ...))$x$data
    traces[[length(traces)]]
  }
  expect_equal(as.character(line()$text), c("Reference interval [0, 2]", "Reference interval [1, 3]"))
  expect_identical(unique(as.character(line(hovertemplate = "Custom")$hovertemplate)), "Custom")
  expect_null(line(add_intervals = FALSE)[["text"]])
})
