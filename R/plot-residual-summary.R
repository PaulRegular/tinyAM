#' Compare observation residual summaries across conditional draws
#'
#' Inspect the distribution of each diagnostic across draws for one fishery
#' or survey. Use the menu to switch statistics. Points show medians and
#' whiskers show central intervals. All pools ages within each draw.
#'
#' @param data The `residual_summary` table from [tidy_tam()] or
#'   [add_residual_summary()], subset to one fleet or survey. A `model`
#'   column distinguishes sample sets.
#' @param colors Optional vector of model colours, named by model or in
#'   model order. By default use [tam_pal()].
#' @details The dashed guide shows a reference value for independent standard
#'   normal residuals. The reference is zero for the mean and lag-one
#'   correlation, one for the standard deviation and about 4.55 percent for
#'   the percentage outside +/-2. Use these guides to explore patterns.
#'   Fitting parameters and correlation between ages can affect the results.
#'   Missing estimates are omitted. Hover for the draw count and number of
#'   observations or adjacent-year pairs.
#' @return A Plotly widget. The plot uses stored summaries without sampling.
#' @examples
#' \dontrun{
#' gaussian <- sample_tam(fit, method = "mle-mvn")
#' gaussian <- add_residual_summary(fit, gaussian)
#' out <- tidy_tam(fit, gaussian)
#' plot_residual_summary(subset(out$residual_summary, type == "catch" & is.na(fleet)))
#' }
#' @seealso [plot_resid()], [vis_tam()]
#' @export
plot_residual_summary <- function(data, colors = NULL) {
  fields <- c("type", "fleet", "survey", "age", "statistic", "est", "lwr",
    "upr", "interval", "n", "n_draws", "method")
  if (!is.data.frame(data) || !nrow(data) || !all(fields %in% names(data))) {
    cli::cli_abort("Supply a nonempty residual summary from {.fn add_residual_summary}.")
  }
  if (nrow(unique(data[c("type", "fleet", "survey")])) != 1L) {
    cli::cli_abort("Select one fishery or survey before plotting.")
  }
  if (is.null(data$model)) {
    data$model <- ifelse(data$method == "mle-mvn", "Gaussian", "Stan")
  }
  if (anyNA(data$model) || anyDuplicated(data[c("model", "age", "statistic")])) {
    cli::cli_abort("Each model needs one row per age and statistic.")
  }
  models <- if (is.factor(data$model)) levels(droplevels(data$model)) else unique(as.character(data$model))
  if (is.null(colors)) colors <- tam_pal(length(models))
  if (!is.null(names(colors))) colors <- colors[models]
  if (length(colors) < length(models) || anyNA(colors)) {
    cli::cli_abort("Supply a colour for every model.")
  }

  labels <- c(mean = "Mean", sd = "Standard deviation", tail = "Outside +/-2 (%)",
    lag1 = "Lag-one correlation")
  refs <- c(mean = 0, sd = 1, tail = 200 * stats::pnorm(-2), lag1 = 0)
  ages <- sort(unique(data$age), na.last = FALSE)
  ticks <- ifelse(is.na(ages), "All", as.character(ages))
  data <- data[is.finite(data$est), , drop = FALSE]
  metrics <- intersect(names(labels), as.character(data$statistic))
  if (!length(metrics)) cli::cli_abort("No residual summary estimates are available.")

  p <- plotly::plot_ly()
  trace_metric <- character()
  offset <- .6 * (seq_along(models) - (length(models) + 1) / 2) / length(models)
  for (metric in metrics) {
    for (i in seq_along(models)) {
      d <- data[data$statistic == metric & data$model == models[i], , drop = FALSE]
      if (!nrow(d)) next
      hover <- paste0(ifelse(is.na(d$age), "All ages", paste("Age", d$age)),
        "<br>Median: ", signif(d$est, 4), "<br>", 100 * d$interval, "% range: [",
        signif(d$lwr, 4), ", ", signif(d$upr, 4), "]<br>", d$n_draws,
        " draws<br>", d$n, if (metric == "lag1") " adjacent-year pairs" else " observations")
      p <- plotly::add_trace(p, type = "scatter", mode = "markers", name = models[i],
        x = match(d$age, ages) + offset[i], y = d$est, visible = metric == metrics[1L],
        marker = list(color = unname(colors[i]), size = 7),
        error_y = list(type = "data", symmetric = FALSE, color = unname(colors[i]), array = d$upr - d$est,
          arrayminus = d$est - d$lwr, thickness = 1.5, width = 3),
        text = hover, hovertemplate = "%{text}<extra>%{fullData.name}</extra>")
      trace_metric <- c(trace_metric, metric)
    }
  }

  # Switch traces, scale and reference together with Plotly's native dropdown.
  views <- lapply(metrics, function(metric) {
    d <- data[data$statistic == metric, , drop = FALSE]
    ref <- refs[[metric]]
    limits <- range(c(d$lwr, d$upr, d$est, ref), finite = TRUE)
    limits <- limits + c(-1, 1) * max(.05, diff(limits) * .08)
    list(yaxis = list(title = labels[[metric]], range = limits, zeroline = FALSE),
      shapes = list(list(type = "line", xref = "paper", x0 = 0, x1 = 1,
        y0 = ref, y1 = ref, layer = "below", line = list(color = "#666666", dash = "dot", width = 1))))
  })
  buttons <- lapply(seq_along(metrics), function(i) {
    list(method = "update", label = labels[[metrics[i]]],
      args = list(list(visible = trace_metric == metrics[i]), views[[i]]))
  })
  plotly::layout(p,
    xaxis = list(title = "Age", tickmode = "array", tickvals = seq_along(ages), ticktext = ticks,
      range = c(.5, length(ages) + .5), zeroline = FALSE),
    yaxis = views[[1L]]$yaxis, shapes = views[[1L]]$shapes,
    updatemenus = list(list(type = "dropdown", buttons = buttons, x = 0, xanchor = "left",
      y = 1.03, yanchor = "bottom")),
    margin = list(l = 60, t = 55, b = 70, r = 20),
    legend = list(orientation = "h", x = 1, xanchor = "right", y = -.26))
}
