# Give the template only the public functions used by these tests. Inheriting
# the test environment would expose private functions and package imports.
dashboard_helpers <- local({
  lines <- readLines(system.file("rmd", "vis_tam.Rmd", package = "tinyAM"))
  first <- match("```{r helpers, include = FALSE}", lines) + 1L
  last <- first + match("```", lines[first:length(lines)]) - 2L
  env <- list2env(list(fits = list(), tam_pal = tinyAM::tam_pal,
    plot_trend = tinyAM::plot_trend, add_plot_buttons = tinyAM::add_plot_buttons),
    parent = baseenv())
  eval(parse(text = lines[first:last]), envir = env)
  env
})

dashboard_html <- function(file) {
  # Embedded Plotly code contains Ctrl-Z, which ends Windows text-mode reads.
  con <- file(file, "rb")
  on.exit(close(con))
  readLines(con, warn = FALSE, encoding = "UTF-8")
}

dashboard_plots_html <- function(html) {
  scripts <- strsplit(html, '<script type="application/json"', fixed = TRUE)[[1L]][-1L]
  widgets <- lapply(scripts, function(script) {
    start <- regexpr(">", script, fixed = TRUE)[1L] + 1L
    end <- regexpr("</script>", script, fixed = TRUE)[1L] - 1L
    json <- substr(script, start, end)
    jsonlite::fromJSON(json, simplifyVector = FALSE)
  })
  lapply(Filter(function(widget) !is.null(widget$x$layout), widgets), function(widget) {
    plot <- widget$x
    for (hook in widget$jsHooks$render) {
      if (identical(hook$data$viewLabel, "Residuals")) attr(plot, "residual_controls") <- hook$data
    }
    plot
  })
}

dashboard_metric <- function(plot) {
  sub("( |<br>)\\(.*\\)$", "", unname(unlist(plot$layout$yaxis$title)))
}
