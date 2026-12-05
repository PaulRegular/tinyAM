#' Plot measured and estimated covariates or their diagnostics
#'
#' @param data A table returned by [tidy_covariates()] or the `covariates`
#'   element of [tidy_tam()].
#' @param covariate Name of the annual series to show.
#' @param view Plot the estimated trajectory and measurements, standardized
#'   measurement residuals, or standardized process innovations.
#' @param ylab Optional y-axis label, such as a covariate name and its units.
#' @param add_whiskers Show measurement uncertainty around observed points in
#'   the trajectory view? Set to `FALSE` to show just the observed points
#'   alongside the fitted trajectory.
#' @details The trajectory uses [plot_trend()] with one line per model.
#' Shading gives the fitted trajectory interval. Points and vertical whiskers
#' show measurements and their supplied uncertainty on the original scale.
#' Measurements shared by several models appear once. The Linear and Log
#' buttons change the display scale. The CI buttons control fitted intervals.
#' The diagnostic views show historical fitted-state residuals and innovations
#' on a signed linear scale. A random walk has its first innovation in year two.
#' @return An interactive Plotly figure.
#' @seealso [tidy_covariates()], [plot_trend()]
#' @export
plot_covariate <- function(data, covariate,
    view = c("trajectory", "residuals", "innovations"), ylab = NULL, add_whiskers = TRUE) {
  view <- match.arg(view)
  d <- data[data$covariate %in% covariate, , drop = FALSE]
  if (length(covariate) != 1L || !nrow(d)) {
    cli::cli_abort("Select one covariate present in the supplied table.")
  }
  if (!"model" %in% names(d)) d$model <- "Fitted trajectory"
  d$model <- droplevels(as.factor(d$model))
  colors <- tam_pal(nlevels(d$model))
  if (is.null(ylab)) {
    ylab <- switch(view, trajectory = covariate,
      residuals = "Standardized measurement residual",
      innovations = "Standardized process innovation")
  }
  if (view != "trajectory") {
    d$value <- if (view == "residuals") d$measurement_residual else d$innovation
    d <- d[is.finite(d$value) & !d$is_proj, , drop = FALSE]
    p <- plotly::plot_ly(d, x = ~year, y = ~value, type = "scatter", mode = "markers",
      color = ~model, colors = colors)
    return(plotly::layout(p, xaxis = list(title = "Year"), yaxis = list(title = ylab)))
  }

  p <- plot_trend(d, ylab = ylab, color = ~model, colors = colors, add_buttons = FALSE)
  obs <- unique(d[is.finite(d$obs), c("year", "obs", "obs_lwr", "obs_upr")])
  if (nrow(obs)) {
    color <- "#333333"
    limits <- c(d$est, d$lwr, d$upr, obs$obs)
    whiskers <- NULL
    if (add_whiskers) {
      whiskers <- list(type = "data", symmetric = FALSE, color = color, width = 0,
        array = obs$obs_upr - obs$obs, arrayminus = obs$obs - obs$obs_lwr)
      limits <- c(limits, obs$obs_lwr, obs$obs_upr)
    }
    p <- plotly::add_markers(p, data = obs, inherit = FALSE, x = ~year, y = ~obs,
      name = "Observed", marker = list(color = color, size = 5), error_y = whiskers)
    p <- plotly::layout(p, yaxis = list(range = .trend_range(limits)))
  }
  add_plot_buttons(p)
}
