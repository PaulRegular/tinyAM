# RTMB environments are shared by R copies. Capture the objective state explicitly.
retro_fit_state <- function(result) {
  lapply(result$fits[[1L]], function(fit) {
    list(parameters = fit$parameter_values, last = fit$obj$env$last.par,
      best = fit$obj$env$last.par.best)
  })
}

test_that("retrospective dashboards preserve folds, forecasts and fit state", {
  fit <- evaluation_fit
  terminal <- tinyAM:::.terminal_year(fit)
  for (forecast in c(FALSE, TRUE)) {
    result <- if (forecast) {
      fit_hindcast(fit, folds = 1, proj_settings = list(F_mult = 1), progress = FALSE)
    } else {
      one_peel
    }
    model <- names(result$fits)[1L]
    if (forecast) result$fits$alternative <- result$fits[[1L]]
    original <- result$fold_diagnostics
    states <- retro_fit_state(result)
    view <- tinyAM:::.retro_dashboard(result, model)
    expect_equal(unname(view$origins), c(terminal, terminal - 1))
    expect_identical(names(view$fits), as.character(view$origins))
    expect_false(any(view$fits[[1L]]$dat$is_proj))
    peel <- view$fits[[2L]]$dat
    expect_equal(peel$years[peel$is_proj], if (forecast) terminal else numeric())

    # The hindcast exercises both historical and forecast traces in one render.
    if ((forecast || extended_tests) && rmarkdown::pandoc_available()) {
      file <- tempfile(fileext = ".html")
      vis_tam(result, model = if (forecast) model else NULL,
        output_file = file, open_file = FALSE, render_args = list(quiet = TRUE),
        background = "User background retained.")
      expect_true(file.exists(file))
      html <- paste(dashboard_html(file), collapse = "\n")
      unlink(file)
      expect_lt(regexpr('<div id="assessment-background" class="section level1"', html, fixed = TRUE)[1L],
        regexpr('<div id="model-structure" class="section level1"', html, fixed = TRUE)[1L])
      expect_false(grepl('id="information-criteria"', html, fixed = TRUE))
      expect_match(html, "<h3[^>]*>Retrospective comparison</h3>")
      expect_match(html, "User background retained.", fixed = TRUE)
      expect_match(html, "Full-data[[:space:]]+reference year:")
      expect_false(grepl("(full data)", html, fixed = TRUE))
      expect_false(grepl("(peel)", html, fixed = TRUE))
      if (forecast) {
        expect_match(html, "Origin:", fixed = TRUE)
        expect_match(html, "Forecast; horizon:", fixed = TRUE)
      }
    }
    expect_identical(result$fold_diagnostics, original)
    expect_identical(retro_fit_state(result), states)
  }
})
