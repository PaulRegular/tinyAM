#' Plot annual population trajectories
#'
#' Compare individual trajectories with the median and a central interval for
#' each year. Select a legend entry to hide or show that layer.
#'
#' @param x Conditional samples from [sample_tam()] or simulations from [sim_tam()].
#' @param variable Annual quantity. Choose `"ssb"`, `"abundance"`, `"biomass"`,
#'   `"recruitment"`, `"F_bar"`, `"M_bar"`, `"production"` or `"production_rate"`.
#' @param n Maximum number of complete trajectories to display. The plot selects
#'   evenly spaced draws across the chains or simulations. All draws contribute
#'   to the median and interval.
#' @param interval Proportion of the distribution in the central interval.
#' @details The conditional credible interval holds the fitted fixed parameters
#'   constant. Check the Stan diagnostics before interpreting these samples.
#'   A simulation interval reflects the uncertainty selected in [sim_tam()].
#'   If only observations vary, all population trajectories coincide.
#' @return An interactive Plotly widget.
#' @examples
#' \dontrun{
#' fit <- fit_tam(cod_obs, years = 1983:2025, ages = 2:14, silent = TRUE)
#' draws <- sample_tam(fit)
#' plot_draws(draws, variable = "ssb")
#' sims <- sim_tam(fit, n = 100)
#' plot_draws(sims, variable = "recruitment", n = 20, interval = 0.8)
#' }
#' @seealso [plot_trend()], [get_ssb()]
#' @export
plot_draws <- function(x, variable = "ssb", n = 50, interval = 0.95) {
  .validate_interval(interval)
  labels <- c(ssb = "SSB", abundance = "Abundance", biomass = "Biomass",
    recruitment = "Recruitment", F_bar = "Average F", M_bar = "Average M",
    production = "Surplus production", production_rate = "Surplus production rate")
  if (!is.character(variable) || length(variable) != 1L || !variable %in% names(labels)) {
    cli::cli_abort("{.arg variable} must be one of {.val {names(labels)}}.")
  }
  if (!is.numeric(n) || length(n) != 1L || !is.finite(n) || n < 1 || n != floor(n)) {
    cli::cli_abort("{.arg n} must be a positive integer.")
  }

  sampled <- inherits(x, "tam_samples")
  if (sampled) {
    data <- x$metadata[[variable]]
    a <- x$population[[variable]]
    if (length(dim(a)) != 3L || !is.data.frame(data) || dim(a)[3L] != nrow(data)) {
      cli::cli_abort("Conditional samples lack annual values for {.val {variable}}.")
    }
    # Iterations run fastest within each chain. Keep the same row across years.
    values <- matrix(a, ncol = nrow(data))
    kind <- "conditional credible"
  } else {
    report <- names(.annual_reports)[match(variable, .annual_reports)]
    tab <- if (is.list(x)) x[[report]]
    if (!is.data.frame(tab) || !nrow(tab) || !all(c("sim", "year", "est") %in% names(tab))) {
      cli::cli_abort("Use samples from {.fn sample_tam} or simulations from {.fn sim_tam}.")
    }
    tab <- tab[order(tab$sim, tab$year), ]
    ids <- unique(tab$sim)
    data <- tab[!duplicated(tab$year), ]
    if (!identical(tab$year, rep(data$year, length(ids))) ||
        !identical(tab$sim, rep(ids, each = nrow(data)))) {
      cli::cli_abort("Each simulation must have one value for every year.")
    }
    values <- matrix(tab$est, ncol = nrow(data), byrow = TRUE)
    kind <- "simulation"
  }

  stats <- .draw_summary(values, interval)
  n <- min(n, nrow(values))
  keep <- floor((seq_len(n) - 0.5) * nrow(values) / n) + 1L
  paths <- values[keep, , drop = FALSE]
  id <- if (sampled) {
    group <- if (identical(x$method, "mle-mvn")) "Batch" else "Chain"
    paste(group, (keep - 1L) %/% dim(a)[1L] + 1L, "draw", (keep - 1L) %% dim(a)[1L] + 1L)
  } else paste("Simulation", ids[keep])

  years <- data$year
  # Gaps between paths let one legend entry control every trajectory.
  plotly::plot_ly() |>
    plotly::add_trace(type = "scatter", x = c(years, rev(years)), y = c(stats$lwr, rev(stats$upr)),
      name = paste0(100 * interval, "% interval"), mode = "lines", fill = "toself",
      line = list(width = 0), color = I("#65B5C8"),
      opacity = 0.5, hoverinfo = "skip") |>
    plotly::add_trace(type = "scatter", x = rep(c(years, NA), n), y = as.vector(rbind(t(paths), NA_real_)),
      name = "Trajectories", mode = "lines", line = list(width = 1), color = I("#006C83"),
      opacity = 0.25, text = rep(id, each = length(years) + 1L),
      hovertemplate = "%{x}<br>%{y}<extra>%{text}</extra>") |>
    plotly::add_trace(type = "scatter", x = years, y = stats$est, name = "Median", mode = "lines",
      text = .interval_hover(kind, stats$lwr, stats$upr, interval),
      hovertemplate = "%{x}<br>%{y}<br>%{text}<extra>Median</extra>",
      color = I("#003F54"), line = list(width = 3)) |>
    plotly::layout(xaxis = list(title = "Year"),
      yaxis = list(title = .unit_label(data, labels[[variable]]),
        range = .trend_range(c(paths, stats$lwr, stats$upr))),
      shapes = .projection_shapes(data, ~year),
      updatemenus = if (!variable %in% .production_reports) .log_linear_buttons,
      legend = list(orientation = "h"))
}
