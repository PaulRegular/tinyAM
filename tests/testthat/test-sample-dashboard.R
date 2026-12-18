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
  inputs <- list(Gaussian = draws, Fitted = fit)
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
  controls <- charts$expected$jsHooks$render[[1L]]$data
  expect_identical(controls$frames, names(inputs))
  plotted <- controls$views[[controls$view + 1L]]$cells[[1L]]$data[[1L]]
  use <- d$model == "Gaussian" & is.finite(d$quantile_res)
  expect_equal(as.numeric(plotted$x), log(d$quantile_pred[use]))
  expect_equal(as.numeric(plotted$y), d$quantile_res[use])
})
