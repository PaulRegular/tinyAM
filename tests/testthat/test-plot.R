## Globals ----

tabs <- tidy_tam(model_list = fits)

## Helpers ----

`%||%` <- function(x, y) if (is.null(x)) y else x
plotly_traces <- function(p) {
  # Materialize traces so we can inspect type/mode/fill/etc.
  plotly::plotly_build(p)$x$data
}
trace_types <- function(p) {
  trs <- plotly_traces(p)
  vapply(trs, function(tr) tr[["type"]] %||% "", character(1))
}
trace_modes <- function(p) {
  trs <- plotly_traces(p)
  vapply(trs, function(tr) tr[["mode"]] %||% "", character(1))
}
trace_fills <- function(p) {
  trs <- plotly_traces(p)
  vapply(trs, function(tr) tr[["fill"]] %||% "", character(1))
}

## plot_trend ----

test_that("plot_trend produces a valid plotly object", {
  p1 <- plot_trend(N_dev$pop$biomass)
  p2 <- plot_trend(tabs$pop$biomass, color = ~model, ylab = "Biomass")

  expect_s3_class(p1, "plotly")
  expect_s3_class(p2, "plotly")

  # After build, there should be a scatter trace with mode 'lines'
  expect_true(any(grepl("lines", trace_modes(p1), fixed = TRUE)))
  expect_true(any(grepl("lines", trace_modes(p2), fixed = TRUE)))
})

test_that("plot_trend handles confidence intervals and log buttons", {
  p <- plot_trend(N_dev$pop$biomass, add_intervals = TRUE, add_buttons = TRUE)
  expect_s3_class(p, "plotly")

  # ribbons materialize as scatter traces with fill='toself'
  expect_true(any(trace_fills(p) == "toself"))

  # updatemenus should include yaxis.type toggle
  umenus <- p$x$layout$updatemenus %||% p$x$layoutAttrs[[1]]$updatemenus
  expect_true(!is.null(umenus))

  btn_args <- unlist(lapply(umenus[[1]]$buttons, `[[`, "args"), recursive = TRUE, use.names = FALSE)
  expect_true(any(grepl("yaxis.type", as.character(btn_args), fixed = TRUE)))
})

test_that("plot_trend keeps confidence ribbons when frames are used", {
  d <- expand.grid(year = 2000:2002, age = 1:2)
  d$est <- d$year - 1999 + d$age
  d$lwr <- d$est - 0.5
  d$upr <- d$est + 0.5
  p <- plot_trend(d, frame = ~age, add_intervals = TRUE)
  built <- plotly::plotly_build(p)

  expect_true(length(built$x$frames) > 0L)
  expect_true(any(trace_fills(p) == "toself"))
})


## plot_covariate ----

test_that("covariate trajectories separate fitted intervals and optional measurement whiskers", {
  d <- data.frame(covariate = "temperature", year = 2001:2004,
    obs = c(-3, NA, 5, NA), obs_lwr = c(-13, NA, -1, NA), obs_upr = c(7, NA, 11, NA),
    est = c(-2, 1, 3, 2), lwr = c(-3, 0, 2, 1), upr = c(-1, 2, 4, 3),
    is_proj = c(FALSE, FALSE, FALSE, TRUE))
  d <- rbind(transform(d, model = "Null"), transform(d, model = "Feedback", est = est + .5))
  build <- function(whiskers) plotly::plotly_build(plot_covariate(d, "temperature",
    ylab = "Temperature (degrees C)", add_whiskers = whiskers))$x
  rv <- plotly_traces(plot_obs_pred(data.frame(year = 2001:2003, obs = 1:3, pred = 2:4)))[[1L]]
  for (whiskers in c(TRUE, FALSE)) {
    plot <- build(whiskers)
    observed <- Filter(function(tr) identical(tr$name, "Observed"), plot$data)
    expect_length(observed, 1L)
    points <- observed[[1L]]
    expect_identical(points$marker$color, rv$marker$color)
    expect_identical(points$opacity, rv$opacity)
    expect_equal(as.numeric(points$x), c(2001, 2003))
    expect_equal(as.numeric(points$y), c(-3, 5))
    expect_equal(plot$layout$yaxis$title, "Temperature (degrees C)")
    expect_equal(plot$layout$shapes[[1L]]$x0, 2003)
    limits <- plot$layout$yaxis$range
    if (whiskers) {
      expect_identical(points$error_y$color, as.character(rv$marker$color))
      expect_identical(points$error_y$width, 0)
      expect_equal(as.numeric(points$error_y$arrayminus), c(10, 6))
      expect_equal(as.numeric(points$error_y$array), c(10, 6))
      expect_lt(limits[1L], -13)
      expect_gt(limits[2L], 11)
    } else {
      expect_null(points$error_y$array)
      expect_gt(limits[1L], -13)
      expect_lt(limits[2L], 11)
      expect_true(limits[1L] <= -3 && limits[2L] >= 5)
    }
    axes <- plot$layout$updatemenus[[1L]]$buttons
    expect_equal(lapply(axes, `[[`, "args"), list(list("yaxis.type", "linear"), list("yaxis.type", "log")))
    ci <- plot$layout$updatemenus[[2L]]$buttons
    expect_equal(vapply(ci, `[[`, "", "label"), c("Show CI", "Hide CI"))
    ribbons <- which(vapply(plot$data, function(tr) identical(tr$fill, "toself"), logical(1)))
    expect_length(ribbons, 2L)
    expect_equal(ci[[2L]]$args[[2L]], ribbons - 1L)
    expect_setequal(vapply(plot$data[-ribbons], `[[`, "", "name"), c("Null", "Feedback", "Observed"))
  }
  expect_error(plot_covariate(d, "unknown"), "Select one covariate")
})

test_that("covariate diagnostics show signed historical measurements and innovations", {
  d <- data.frame(covariate = "temperature", year = 2001:2004,
    measurement_residual = c(-2, NA, .4, NA), innovation = c(NA, -.7, .9, 1.5),
    is_proj = c(FALSE, FALSE, FALSE, TRUE))
  for (view in c("residuals", "innovations")) {
    plot <- plotly::plotly_build(plot_covariate(d, "temperature", view))$x
    trace <- plot$data[[1L]]
    expect_equal(trace$mode, "markers")
    expect_equal(as.numeric(trace$x), if (view == "residuals") c(2001, 2003) else c(2002, 2003))
    expect_equal(as.numeric(trace$y), if (view == "residuals") c(-2, .4) else c(-.7, .9))
    expect_null(plot$layout$updatemenus)
  }
})

## plot_heatmap ----

test_that("plot_heatmap works for single dataset", {
  p <- plot_heatmap(N_dev$pop$F, zlab = "F")
  expect_s3_class(p, "plotly")
  expect_true(any(trace_types(p) == "heatmap"))
})

test_that("plot_heatmap aborts when frame is supplied", {
  expect_error(
    plot_heatmap(tabs$pop$F, zlab = "F", frame = ~model),
    class = "rlang_error"
  )
})

## plot_obs_pred ----

test_that("plot_obs_pred includes both observed (markers) and predicted (lines)", {
  p <- plot_obs_pred(N_dev$obs_pred$catch, frame = ~age)
  expect_s3_class(p, "plotly")

  modes <- suppressWarnings(trace_modes(p))
  expect_true(any(grepl("markers", modes, fixed = TRUE)))
  expect_true(any(grepl("lines", modes, fixed = TRUE)))
})

test_that("empty observed ages retain prediction traces in every frame", {
  d <- expand.grid(year = 2000:2002, age = 1:3)
  d$obs <- ifelse(d$age < 3, NA_real_, 10)
  d$pred <- 11
  original <- d
  built <- plotly::plotly_build(plot_obs_pred(d, frame = ~age))
  expect_identical(d, original)
  expect_equal(length(built$x$data), 2L)
  for (frame in built$x$frames) {
    expect_equal(frame$traces, 0:1)
    expect_equal(
      vapply(frame$data, `[[`, character(1), "mode"),
      c("markers", "lines")
    )
    expect_equal(as.numeric(frame$data[[2]]$y), rep(11, 3))
  }
})

test_that("missing reference predictions retain model traces in catch frames", {
  d <- expand.grid(year = 2000:2002, age = 1:3, model = c("Official", "tinyAM"))
  d$obs <- ifelse(d$age < 3, NA_real_, 10)
  d$pred <- ifelse(d$model == "tinyAM", 11, NA_real_)
  built <- plotly::plotly_build(plot_obs_pred(d, frame = ~age, color = ~model))
  expect_equal(length(built$x$data), 3L)
  for (frame in built$x$frames) {
    expect_equal(frame$traces, 0:2)
    expect_equal(
      vapply(frame$data, `[[`, character(1), "mode"),
      c("markers", "lines", "lines")
    )
  }
})

## plot_bubbles ----

test_that("plot_bubbles produces marker traces", {
  p <- plot_bubbles(N_dev$obs_pred$catch)
  expect_s3_class(p, "plotly")
  expect_true(any(grepl("markers", trace_modes(p), fixed = TRUE)))
})

test_that("plot_bubbles supports model comparisons via frame", {
  p <- plot_bubbles(tabs$obs_pred$index, frame = ~model)
  expect_s3_class(p, "plotly")
  # still at least one marker trace after build
  expect_true(any(grepl("markers", trace_modes(p), fixed = TRUE)))
})

## plot_resid ----

test_that("plot_resid works with default and custom x", {
  p1 <- plot_resid(N_dev$obs_pred$catch)
  p2 <- plot_resid(N_dev$obs_pred$catch, x = ~age, xlab = "Age")

  expect_s3_class(p1, "plotly")
  expect_s3_class(p2, "plotly")

  # after build, there should be marker traces
  expect_true(any(grepl("markers", trace_modes(p1), fixed = TRUE)))
  expect_true(any(grepl("markers", trace_modes(p2), fixed = TRUE)))
})

## plot_par ----

test_that("plot_par produces a valid plotly object with segments and markers", {
  # use small subset of fixed parameters from tidy_tam
  df <- tabs$fixed_par |> subset(grepl("q|sd", par))

  p1 <- plot_par(df)
  p2 <- plot_par(df, color = ~model)

  expect_s3_class(p1, "plotly")
  expect_s3_class(p2, "plotly")

  # after build, should include scatter traces (segments + markers)
  modes1 <- suppressWarnings(trace_modes(p1))
  modes2 <- suppressWarnings(trace_modes(p2))
  types1 <- suppressWarnings(trace_types(p1))
  types2 <- suppressWarnings(trace_types(p2))

  # expect scatter traces
  expect_true(any(types1 == "scatter"))
  expect_true(any(types2 == "scatter"))

  # expect markers present
  expect_true(any(grepl("markers", modes1, fixed = TRUE)))
  expect_true(any(grepl("markers", modes2, fixed = TRUE)))

  # expect at least one trace with line (segments)
  expect_true(any(vapply(plotly_traces(p1), function(x) {
    !is.null(x$line)
  }, logical(1))))
})
