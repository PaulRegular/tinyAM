test_that("sample prediction overlays use one observed trace and draw-wise annual summaries", {
  ids <- c("Stan", "Fitted", "Gaussian")
  cols <- stats::setNames(tam_pal(3), ids)
  d <- expand.grid(year = 2001:2003, age = 2:3, model = ids)
  d$survey <- "RV"
  d$unit <- "fish"
  d$is_proj <- FALSE
  d$obs <- rep(1:6, 3)
  d$pred <- seq_len(nrow(d))
  d$interval_type <- ifelse(d$model == "Fitted", NA_character_, "conditional credible")
  d$lwr <- d$pred * .8
  d$upr <- d$pred * 1.2
  attr(d, "interval") <- .9

  # Annual medians deliberately differ from the sum of the two age medians.
  annual <- d[d$age == 2, setdiff(names(d), c("age", "obs", "pred"))]
  annual$est <- seq_len(nrow(annual)) * 100
  attr(annual, "interval") <- .9
  totals <- annual[annual$model != "Fitted", ]
  observed <- annual[annual$model == "Fitted", ]
  pop <- list(total_yield = observed, total_yield_pred = annual)
  plots <- list(
    plot_obs_pred(d, color = ~model, colors = cols, frame = ~age),
    dashboard_helpers$plot_total_yield(pop, cols),
    dashboard_helpers$plot_aggregate_index(d, cols, totals)
  )
  for (i in seq_along(plots)) {
    traces <- plotly::plotly_build(plots[[i]])$x$data
    names(traces) <- vapply(traces, `[[`, "", "name")
    expect_setequal(names(traces), c("Observed", ids))
    expect_length(traces$Observed$y, 3L)
    expect_match(traces$Stan$text[1], "90% conditional credible interval", fixed = TRUE)
    expect_equal(as.numeric(traces$Stan$y), (1:3) * if (i == 1L) 1 else 100)
    expect_equal(as.numeric(traces$Gaussian$y), if (i == 1L) 13:15 else (7:9) * 100)
  }

  # Each model frame needs its own copy of the shared observations.
  one_age <- d[d$age == 2, ]
  frames <- plotly::plotly_build(plot_obs_pred(one_age, frame = ~model))$x$frames
  expect_equal(vapply(frames, `[[`, "", "name"), ids)
  for (frame in frames) {
    rows <- one_age[one_age$model == frame$name, ]
    expect_equal(frame$traces, 0:1)
    expect_equal(as.numeric(frame$data[[1]]$y), rows$obs)
    expect_equal(as.numeric(frame$data[[2]]$y), rows$pred)
  }

  by_age <- transform(d[d$model == "Fitted", ], fleet = "A", est = age)
  fleet <- .fleet_yield_data(list(yield_by_fleet = by_age, yield_pred_by_fleet = by_age,
    total_yield_pred_by_fleet = transform(totals, fleet = "A")), "A")
  expect_equal(fleet$pred[fleet$model == "Fitted"], rep(5, 3))
  expect_equal(fleet$pred[fleet$model == "Gaussian"], (7:9) * 100)
  expect_true(all(is.na(fleet$obs[fleet$model == "Stan"])))
})

test_that("dashboard diagnostics retain sampled states without adding them to model checks", {
  fit <- evaluation_fit
  draws <- suppressMessages(sample_tam(fit, method = "mle-mvn", iter = 5L, chains = 1L))
  inputs <- list(Gaussian = add_residual_summary(fit, draws, interval = .8), Fitted = fit)
  env <- list2env(list(fits = inputs, interval = .95, retro_view = NULL,
    process_seed = 12L, residual_seed = 13L), parent = environment(vis_tam))
  lines <- readLines(system.file("rmd", "vis_tam.Rmd", package = "tinyAM"))
  for (chunk in c("data", "helpers")) {
    first <- grep(paste0("```{r ", chunk, ","), lines, fixed = TRUE) + 1L
    last <- first + match("```", lines[first:length(lines)]) - 2L
    eval(parse(text = lines[first:last]), envir = env)
  }
  expect_identical(names(env$check_models), "Fitted")
  d <- env$obs_pred$index
  expect_identical(levels(d$model), names(inputs))
  charts <- env$make_resid_plots(d)
  expect_true(all(c("qq", "bubbles", "expected") %in% names(charts)))
  bubbles <- charts$bubbles$jsHooks$render[[1L]]$data
  for (i in seq_along(bubbles$frames)) {
    x <- d[d$model == bubbles$frames[i], ]
    rows <- paste(x$year, x$age, sep = "/")
    for (trace in bubbles$views[[3L]]$cells[[i]]$data) {
      idx <- match(paste(trace$x, trace$y, sep = "/"), rows)
      expect_equal(as.numeric(trace$marker$size), abs(x$quantile_res[idx]))
    }
  }
  controls <- charts$expected$jsHooks$render[[1L]]$data
  expect_identical(controls$frames, names(inputs))
  expect_identical(controls$viewOptions[[1L]]$labels, "Quantile")
  expect_true(controls$viewOptions[[1L]]$drawOnly)
  expect_identical(controls$viewOptions[[2L]]$labels, c("Standardized", "Quantile"))
  plotted <- controls$views[[controls$view + 1L]]$cells[[1L]]$data[[1L]]
  use <- d$model == "Gaussian" & is.finite(d$quantile_res)
  expect_equal(as.numeric(plotted$x), log(d$quantile_pred[use]))
  expect_equal(as.numeric(plotted$y), d$quantile_res[use])

  expect_null(env$residual_summary_plot("catch", "Unknown"))
  expect_s3_class(env$residual_summary_plot("catch"), "plotly")
  p <- plotly::plotly_build(env$residual_summary_plot("index", as.character(d$survey[1L])))$x
  expect_identical(p$data[[1L]]$name, "Gaussian")
  expect_match(p$data[[1L]]$text[1L], "80% range", fixed = TRUE)
  env$tabs$residual_summary <- NULL
  expect_null(env$residual_summary_plot("catch"))
})

test_that("across-draw controls keep each model's intervals, counts and reference values", {
  d <- expand.grid(age = c(NA, 3, 8), model = c("Stan", "Gaussian"),
    statistic = c("mean", "sd", "tail", "lag1"))
  d$type <- "catch"
  d$survey <- NA_character_
  d$fleet <- "Line"
  d$method <- ifelse(d$model == "Stan", "mle-mcmc", "mle-mvn")
  d$n_draws <- 100L
  d$n <- ifelse(is.na(d$age), 20L, 10L)
  d$interval <- .95
  d$est <- seq_len(nrow(d)) / 30
  d$est[d$statistic == "lag1" & d$age %in% 3] <- NA_real_
  d$lwr <- d$est - .1
  d$upr <- d$est + .15
  cols <- stats::setNames(tam_pal(3), c("Fitted", "Gaussian", "Stan"))
  p <- plotly::plotly_build(plot_residual_summary(d, colors = cols))$x
  expect_identical(p$layout$xaxis$ticktext, c("All", "3", "8"))
  expect_identical(vapply(p$data, `[[`, "", "name"), rep(levels(d$model), 4))
  expect_identical(p$data[[1]]$marker$color, cols[["Stan"]])
  expect_identical(p$data[[2]]$error_y$color, cols[["Gaussian"]])
  expect_equal(as.numeric(p$data[[1]]$error_y$arrayminus), rep(.1, 3))
  expect_equal(as.numeric(p$data[[1]]$error_y$array), rep(.15, 3))
  expect_equal(as.numeric(p$data[[7]]$y), d$est[c(19, 21)])
  expect_match(p$data[[7]]$text[1], "100 draws<br>20 adjacent-year pairs", fixed = TRUE)
  buttons <- p$layout$updatemenus[[1]]$buttons
  expect_equal(vapply(buttons, function(b) b$args[[2]]$shapes[[1]]$y0, numeric(1)),
    c(0, 1, 200 * pnorm(-2), 0))
  for (i in seq_along(buttons)) {
    expect_identical(which(buttons[[i]]$args[[1]]$visible), c(2L * i - 1L, 2L * i))
  }
  expect_error(plot_residual_summary(rbind(d, transform(d, fleet = "Trawl"))), "one fishery")
  expect_error(plot_residual_summary(d, colors = "red"), "colour")
  expect_error(plot_residual_summary(transform(d, est = NA_real_)), "No residual")
})
