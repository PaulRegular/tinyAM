#' Tidy measurements and trajectories for annual latent covariates
#'
#' Obtain one row per model year and covariate. Annual measurements and their
#' supplied uncertainty are kept separate from the estimated trajectory. A
#' declared series appears even when no population or observation formula uses it.
#'
#' @param fit A model returned by [fit_tam()].
#' @param interval Coverage of the normal-approximation intervals.
#' @return A data frame with native-scale estimates, measurements and intervals,
#' standardized measurement residuals and process innovations. Projected years
#' have missing measurements. Measurement residuals condition on the fitted
#' state and can be affected by shrinkage. An empty data frame indicates that
#' the model has no declared covariates.
#' @seealso [tidy_tam()], [density_dependent()]
#' @export
tidy_covariates <- function(fit, interval = .95) {
  fit <- .require_tam_fit(fit, arg = "fit")
  if (!length(fit$dat$covariates)) return(data.frame())
  if (length(interval) != 1L || !is.finite(interval) || interval <= 0 || interval >= 1) {
    cli::cli_abort("Supply an interval between zero and one.")
  }
  z <- stats::qnorm((1 + interval) / 2)
  state <- fit$rep$covariate_state
  sdr <- fit[["sdrep"]]
  se <- if (!is.null(sdr) && isTRUE(sdr$pdHess)) {
    as.list(sdr, "Std. Error", report = TRUE)$covariate_state
  }
  if (is.null(se)) se <- matrix(NA_real_, nrow(state), ncol(state))
  innovations <- fit$rep$covariate_innovation
  pieces <- lapply(seq_along(fit$dat$covariates), function(j) {
    s <- fit$dat$covariates[[j]]
    inverse <- if (s$process_scale == "log") exp else identity
    x <- state[, j]
    data.frame(covariate = names(fit$dat$covariates)[j], year = fit$dat$years,
      source = s$source, process = s$process, scale = s$process_scale,
      obs = s$obs, obs_sd = s$obs_sd, obs_lwr = inverse(s$y - z * s$se),
      obs_upr = inverse(s$y + z * s$se), est = inverse(x),
      lwr = inverse(x - z * se[, j]), upr = inverse(x + z * se[, j]),
      measurement_residual = (s$y - x) / s$se, innovation = innovations[, j],
      is_proj = fit$dat$is_proj, row.names = NULL)
  })
  do.call(rbind, pieces)
}

#' Plot measured and estimated covariates or their diagnostics
#'
#' @param data A table returned by [tidy_covariates()] or the `covariates`
#'   element of [tidy_tam()].
#' @param covariate Name of the annual series to show.
#' @param view Plot the estimated trajectory and measurements, standardized
#'   measurement residuals, or standardized process innovations.
#' @return An interactive plotly figure.
#' @export
plot_covariate <- function(data, covariate, view = c("trajectory", "residuals", "innovations")) {
  view <- match.arg(view)
  d <- data[data$covariate %in% covariate, , drop = FALSE]
  if (length(covariate) != 1L || !nrow(d)) cli::cli_abort("Select one covariate present in the supplied table.")
  if (!"model" %in% names(d)) d$model <- "Fitted trajectory"
  groups <- split(d, d$model, drop = TRUE)
  colors <- tam_pal(length(groups))
  p <- plotly::plot_ly()
  for (i in seq_along(groups)) {
    s <- groups[[i]]
    if (view == "trajectory") {
      if (any(is.finite(s$lwr) & is.finite(s$upr))) {
        p <- plotly::add_ribbons(p, data = s, x = ~year, ymin = ~lwr, ymax = ~upr,
          fillcolor = grDevices::adjustcolor(colors[i], alpha.f = .14),
          line = list(width = 0), showlegend = FALSE, hoverinfo = "skip")
      }
      p <- plotly::add_lines(p, data = s, x = ~year, y = ~est, name = names(groups)[i],
        line = list(color = colors[i]))
    } else {
      y <- if (view == "residuals") s$measurement_residual else s$innovation
      take <- is.finite(y) & !s$is_proj
      p <- plotly::add_markers(p, x = s$year[take], y = y[take],
        name = names(groups)[i], marker = list(color = colors[i]))
    }
  }
  if (view == "trajectory") {
    o <- unique(d[is.finite(d$obs), c("year", "obs", "obs_lwr", "obs_upr")])
    p <- plotly::add_markers(p, x = o$year, y = o$obs, name = "Observed",
      marker = list(color = "#333333", size = 5), error_y = list(type = "data",
        symmetric = FALSE, array = o$obs_upr - o$obs, arrayminus = o$obs - o$obs_lwr))
  }
  plotly::layout(p, xaxis = list(title = "Year"), yaxis = list(title = switch(view,
    trajectory = covariate, residuals = "Standardized measurement residual",
    innovations = "Standardized process innovation")))
}
