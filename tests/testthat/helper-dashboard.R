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
