.log_linear_buttons <- list(
  list(
    type = "buttons",
    y = 1, x = 0, pad = list(r = 60), xanchor = "right", yanchor = "top",
    buttons = list(
      list(method = "relayout", args = list("yaxis.type", "linear"), label = "Linear"),
      list(method = "relayout", args = list("yaxis.type", "log"), label = "Log")
    )
  )
)

.add_observed_points <- function(p, ..., error_y = NULL) {
  colour <- "grey40"
  if (!is.null(error_y)) error_y$color <- plotly::toRGB(colour)
  plotly::add_markers(p, ..., name = "Observed", color = I(colour),
    opacity = 0.5, error_y = error_y)
}

.forecast_hover <- function(data) {
  if (!all(c("fold", "year") %in% names(data))) return(rep("", nrow(data)))
  horizon <- if ("horizon" %in% names(data)) data$horizon else pmax(0, data$year - data$fold)
  paste0("<br>Origin: ", data$fold, "<br>",
    ifelse(horizon > 0, paste0("Forecast; horizon: ", horizon), "Historical"))
}

.projection_shapes <- function(data, x) {
  if (!identical(all.vars(x), "year") || !any(data[["is_proj"]], na.rm = TRUE)) return(NULL)

  # Retrospective fits can share a separator only when their forecast origins agree.
  if ("fold" %in% names(data)) {
    origins <- unique(data$fold[!is.na(data$fold)])
    if (length(origins) != 1L) return(NULL)
    boundary <- as.numeric(origins)
  } else {
    boundary <- suppressWarnings(max(data$year[!data$is_proj], na.rm = TRUE))
  }
  if (!is.finite(boundary)) return(NULL)
  list(list(
    type = "line", x0 = boundary, x1 = boundary,
    y0 = 0, y1 = 1, yref = "paper",
    line = list(dash = "dot", width = 1, color = "black")
  ))
}

.interval_hover <- function(type, lwr, upr, level = NULL) {
  percent <- if (is.null(level)) "" else paste0(100 * level, "% ")
  label <- ifelse(type == "as supplied", "Reference interval",
    paste0(percent, type, " interval"))
  limits <- paste0(label, " [", signif(lwr, 4), ", ", signif(upr, 4), "]")
  ifelse(is.finite(lwr) & is.finite(upr), limits, "Interval unavailable")
}

.forecast_plot_args <- function(data, args) {
  if ("fold" %in% names(data) && is.null(args$text) && is.null(args$hovertemplate)) {
    args$text <- ~paste0("Origin: ", fold, "<br>",
      ifelse(year > fold, paste0("Forecast; horizon: ", year - fold), "Historical"))
  }
  args
}

#' @name plot_tam
#' @rdname plot_tam
#' @export
add_plot_buttons <- function(p) {
  pb <- plotly::plotly_build(p)
  # Keep the original widget editable for callers adding more layers.
  p$x$layout$updatemenus <- .trend_menus(pb$x$data)
  if (!is.null(pb$x$frames)) p$x$frames <- pb$x$frames
  p
}

# Once a view has all its layers, keep the built traces and Plotly's animation
# controls. Empty trends have no x coordinates and need no extra controls.
.build_trend <- function(p) {
  p <- plotly::plotly_build(p)
  if (any(lengths(lapply(p$x$data, "[[", "x")) > 0L)) {
    p$x$layout$updatemenus <- c(.trend_menus(p$x$data), p$x$layout$updatemenus)
  }
  p
}

.trend_menus <- function(data_traces) {
  # find ribbon traces (CI)
  rib_idx <- which(vapply(
    data_traces,
    function(tr) identical(tr$type, "scatter") &&
      ((!is.null(tr$fill) && nzchar(tr$fill)) || (is.list(tr$meta) && isTRUE(tr$meta$tam_ci))),
    logical(1)
  ))

  menus <- .log_linear_buttons

  if (length(rib_idx)) {
    idx0 <- as.integer(rib_idx - 1L)
    ci_menu <- list(
      type = "buttons",
      y = 1, x = 0, pad = list(r = 60, t = 75), xanchor = "right", yanchor = "top",
      buttons = list(
        list(
          label = "Show CI",
          method = "restyle",
          args = list(list(visible = rep(TRUE, length(idx0))), idx0)
        ),
        list(
          label = "Hide CI",
          method = "restyle",
          args = list(list(visible = rep(FALSE, length(idx0))), idx0)
        )
      )
    )
    menus <- c(menus, list(ci_menu))
  }

  menus
}


