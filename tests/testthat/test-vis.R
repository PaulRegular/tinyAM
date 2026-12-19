## vis_tam ----

dashboard_residuals <- function(plots) {
  Filter(function(plot) !is.null(attr(plot, "residual_controls", exact = TRUE)), plots)
}

test_that("vis_tam renders cleanly and produces an HTML output", {
  skip_if(!rmarkdown::pandoc_available())
  original_search <- search()
  tmpfile <- tempfile(fileext = ".html")
  on.exit(unlink(tmpfile), add = TRUE)
  templates <- system.file("rmd", package = "tinyAM")
  original_files <- list.files(templates)
  names(fits) <- paste0("models$", names(fits))
  fits[[1L]]$call$data <- quote(inputs$cod_obs)
  annual <- fits[[1L]]$pop[unname(.annual_reports)]
  draws <- structure(list(
    population = lapply(annual, function(d) array(rep(d$est, each = 2L) * c(.8, 1.4),
      dim = c(2L, 1L, nrow(d)))),
    metadata = lapply(annual, function(d) d[c("year", "unit", "is_proj")])
  ), class = "tam_samples")

  expect_no_error({
    vis_tam(c(fits, list(Conditional = draws)),
      output_file = tmpfile, open_file = FALSE,
      render_args = list(quiet = TRUE, clean = FALSE)
    )
  })

  expect_identical(search(), original_search)
  expect_identical(list.files(templates), original_files)
  expect_true(file.exists(tmpfile))
  expect_match(readLines(tmpfile, n = 1L), "<!DOCTYPE html>", fixed = TRUE)
  html <- paste(dashboard_html(tmpfile), collapse = "\n")
  calls <- regmatches(html, regexpr('(?s)<div id="function-calls".*?</table>', html, perl = TRUE))
  expect_match(calls, "inputs$cod_obs", fixed = TRUE)
  expect_false(grepl("<math", calls, fixed = TRUE))
  for (model in names(fits)) {
    expect_match(calls, model, fixed = TRUE)
    expect_match(html, paste0("<h4>", model, "</h4>"), fixed = TRUE)
  }
  expect_match(html, 'download="catch.csv"', fixed = TRUE)
  expect_false(grepl('id="assessment-background"', html, fixed = TRUE))
  expect_match(regmatches(html, regexpr('<div id="[^"]+" class="section level1"', html)),
    'id="model-structure"', fixed = TRUE)
  expect_match(html, "Population covariates", fixed = TRUE)
  expect_match(html, "allometric_M_assumption", fixed = TRUE)
  expect_match(html, 'id="diagnostics" class="section level1" data-navmenu="Tables"', fixed = TRUE)
  criteria_page <- '<div id="information-criteria" class="section level1" data-navmenu="Tables">'
  expect_match(html, criteria_page, fixed = TRUE)
  criteria <- strsplit(html, criteria_page, fixed = TRUE)[[1L]][2L]
  expect_match(criteria, '<tr class="header">[[:space:]]*<th[^>]*>[[:space:]]*Model[[:space:]]*</th>')
  expect_match(criteria, "<th[^>]*>[[:space:]]*Marginal NLL[[:space:]]*</th>")
  expect_match(criteria, "<th[^>]*>[[:space:]]*Conditional NLL[[:space:]]*</th>")
  expect_false(grepl('<div id="comparison-group-1" class="section level4">', criteria, fixed = TRUE))
  expect_match(criteria, "</table>[[:space:]]*<blockquote>[[:space:]]*<p>Compare criteria within a group")
  expect_match(html, "Numerical checks", fixed = TRUE)
  expect_match(html, "Structural checks", fixed = TRUE)
  expect_match(html, "Advisory findings", fixed = TRUE)
  expect_match(html, "Annual trends", fixed = TRUE)
  expect_match(html, "Age profiles", fixed = TRUE)
  expect_match(html, 'data-default-view="annual"', fixed = TRUE)
  expect_match(html, 'data-default-view="profile"', fixed = TRUE)
  expect_match(html, "<h3>Average F</h3>", fixed = TRUE)
  expect_false(grepl("<h3>Mean F</h3>", html, fixed = TRUE))
  plots <- dashboard_plots_html(html)
  expect_false(grepl("Conditional", calls, fixed = TRUE))
  expect_match(html, 'download="biomass.csv"', fixed = TRUE)
  # Flexdashboard extracts only a trailing blockquote from each chart.
  note <- paste0("</script>\\s*<blockquote>\\s*<p>Annual trends for <strong>Conditional</strong>",
    "\\s+show\\s+posterior\\s+medians\\s+and\\s+95%\\s+credible\\s+intervals[^<]*</p>\\s*</blockquote>\\s*</div>")
  expect_length(regmatches(html, gregexpr(note, html, perl = TRUE))[[1L]], 6L)
  conditional <- Filter(function(p) {
    any(grepl("conditional credible interval", unlist(lapply(p$data, `[[`, "text"))))
  }, plots)
  expect_length(conditional, 6L)
  ssb <- Filter(function(p) identical(dashboard_metric(p), "SSB"), conditional)[[1L]]
  lines <- Filter(function(tr) isTRUE(tr$showlegend) || is.null(tr$showlegend), ssb$data)
  expect_identical(vapply(lines, `[[`, "", "name"), c(names(fits), "Conditional"))
  expect_match(lines[[1]]$text[[1]], "95% confidence interval [", fixed = TRUE)
  expect_match(lines[[3]]$text[[1]], "95% conditional credible interval [", fixed = TRUE)
  expect_match(lines[[3]]$hovertemplate[[1]], "%{text}", fixed = TRUE)
  expect_equal(unlist(lines[[3]]$y), annual$ssb$est * 1.1, tolerance = 1e-6)
  age_year_plots <- Filter(
    function(p) any(dashboard_metric(p) %in% c("N", "F", "M", "Selectivity", "Catch", "Abundance index")),
    plots
  )
  for (metric in c("N", "F", "M", "Selectivity", "Catch", "Abundance index")) {
    views <- Filter(function(p) identical(dashboard_metric(p), metric), age_year_plots)
    expect_true(all(c("Year", "Age") %in% vapply(views, function(p) {
      unlist(p$layout$xaxis$title)
    }, character(1))))
  }
  expect_match(html, "Adjusted maximum", fixed = TRUE)
  expect_match(html, 'data-navmenu="Parameters"', fixed = TRUE)
  expect_match(html, "<h1>Fixed</h1>", fixed = TRUE)
  expect_match(html, "<h1>Random</h1>", fixed = TRUE)
  random_page <- strsplit(html, '<div id="random" class="section level1"', fixed = TRUE)[[1L]][2L]
  random_page <- strsplit(random_page, '<div id="diagnostics"', fixed = TRUE)[[1L]][1L]
  n_marker <- if (grepl('data-tab-group="N"', random_page, fixed = TRUE)) 'data-tab-group="N"' else "<h3>N</h3>"
  primary <- c("<h3>Recruitment</h3>", n_marker, "<h3>F</h3>", "<h3>M</h3>",
    'data-tab-group="Process deviations"', 'data-tab-group="Joint-sample residuals"')
  positions <- vapply(primary, function(marker) regexpr(marker, random_page, fixed = TRUE)[1L], integer(1))
  expect_true(all(positions > 0))
  expect_true(all(diff(positions) > 0))
  expect_false(grepl("<h3>[NFM] deviations</h3>", random_page))
  expect_match(random_page, 'data-dropdown-tabs="true"', fixed = TRUE)
  expect_false(grepl("data-process-tab", random_page, fixed = TRUE))
  for (group in c("Process deviations", "Joint-sample residuals")) {
    expect_length(gregexpr(paste0('data-tab-group="', group, '"'), random_page, fixed = TRUE)[[1]], 2L)
  }
  expect_match(html, "<h3>Process SDs</h3>", fixed = TRUE)
  expect_match(html, "<h3>Observation SDs</h3>", fixed = TRUE)
  expect_match(html, "<h3>Initial abundance</h3>", fixed = TRUE)
  parameter_plots <- Filter(
    function(p) identical(unlist(p$layout$xaxis$title), "Estimate"),
    plots
  )
  initial <- Filter(
    function(p) any(grepl("r0", unlist(lapply(p$data, `[[`, "y")), fixed = TRUE)),
    parameter_plots
  )
  expect_length(initial, 1L)
  expect_false(any(grepl("sd_|phi_|q", unlist(lapply(initial[[1]]$data, `[[`, "y")))))

  residuals <- dashboard_residuals(plots)
  expect_gt(length(residuals), 0L)
  sampled <- unname(vapply(fits, function(fit) {
    identical(attr(fit$obs_pred, "quantile")$method, "mle-mvn")
  }, logical(1)))
  expect_true(any(sampled))
  expected_types <- c("standardized", "osa", if (any(sampled)) "quantile")
  for (plot in residuals) {
    expect_length(plot$frames, 0L)
    controls <- attr(plot, "residual_controls", exact = TRUE)
    expect_identical(controls$frameLabel, "Model")
    expect_identical(unlist(controls$frames), names(fits))
    expect_identical(unlist(controls$defaultViews), ifelse(sampled, 2L, 0L))
    expect_true(controls$showSelector)
    expect_identical(lapply(controls$viewOptions, function(options) unlist(options$labels)),
      lapply(sampled, function(x) if (x) c("Standardized", "Quantile") else "Standardized / Quantile"))
    views <- controls$views
    expect_identical(vapply(views, `[[`, character(1), "type"), expected_types)
    for (view in views) {
      expect_length(view$cells, length(fits))
      for (i in seq_along(view$cells)) {
        cell <- view$cells[[i]]
        expect_length(cell$status, 1L)
        status <- cell$status[[1L]]
        expect_identical(status$model, names(fits)[i])
        expect_identical(status$residual_type, view$type)
        x <- unlist(lapply(cell$data, `[[`, "x"))
        y <- unlist(lapply(cell$data, `[[`, "y"))
        expect_length(x, status$n)
        expect_length(y, status$n)
        if (view$type %in% c("standardized", "quantile")) {
          expect_gt(status$n, 0L)
          expect_true(all(is.finite(y)))
        } else {
          expect_length(cell$data, 0L)
        }
      }
    }
    initial <- views[[controls$view + 1L]]$cells[[controls$frame + 1L]]
    expect_identical(lapply(plot$data, `[`, c("x", "y")),
      lapply(initial$data, `[`, c("x", "y")))
  }
})

expect_formula_effect_plots <- function(html, plots) {
  expect_match(html, "Catchability random walk (year by age)", fixed = TRUE)
  expect_match(html, "Catchability AR1 (year by q block)", fixed = TRUE)
  expect_match(html, "Catchability IID (age)", fixed = TRUE)
  expect_match(html, "<h4[^>]*>[[:space:]]*Reference series[[:space:]]*</h4>")
  expect_false(grepl("Changes between steps:|Effect after scaling by|Zero means no change", html))
  effects <- Filter(function(p) any(grepl("Effect on catchability", unlist(p$layout$yaxis$title))), plots)
  expect_length(effects, 3L)
  for (p in effects) {
    expect_equal(p$layout$yaxis$type, "linear")
    expect_lt(unlist(p$layout$yaxis$range)[1], 0)
    expect_false(any(grepl("yaxis.type", unlist(p$layout$updatemenus), fixed = TRUE)))
  }
  framed <- Filter(function(p) length(p$frames) > 1L, effects)
  expect_gt(length(framed), 0)
  expect_true(any(vapply(framed, function(p) {
    any(vapply(
      p$data,
      function(trace) !is.null(trace$fill) && grepl("^to", trace$fill), logical(1)
    ))
  }, logical(1))))
}

test_that("dashboard helpers work outside the package render environment", {
  label <- "Survey $q [2|3]"
  data <- data.frame(model = factor(label))
  escaped <- dashboard_helpers$.dashboard_label(label)
  expect_identical(escaped, "Survey \\$q &#91;2&#124;3&#93;")
  table <- dashboard_helpers$.dashboard_table(data, format = "pipe")
  expect_true(any(grepl(escaped, table, fixed = TRUE)))
  expect_identical(as.character(data$model), label)
  link <- dashboard_helpers$table_link(data, "survey")
  expect_match(as.character(link), "survey.csv", fixed = TRUE)
})

test_that("formula-effect labels describe the component and process plainly", {
  effect <- data.frame(component = "F", process = "rw", variable = "year", by = NA_character_)
  expect_identical(dashboard_helpers$.formula_effect_label(effect), "F random walk (year)")
  effect$component <- "M"
  effect$process <- "ar1"
  effect$by <- "age_block"
  expect_identical(dashboard_helpers$.formula_effect_label(effect), "M AR1 (year by age block)")
  effect$component <- "q"
  effect$process <- "iid"
  effect$variable <- "age"
  effect$by <- "survey"
  expect_identical(dashboard_helpers$.formula_effect_label(effect), "Catchability IID (age by survey)")
})

test_that("fixed parameter groups isolate abundance and preserve every coefficient", {
  par <- c(
    "r0", "n0", "sd_f", "sd_mu_M_rw_year", "sd_q_iid_year",
    "sd_catch", "sd_index", "q", "logit_q", "dq", "q_a50_logistic_age",
    "q_slope_logistic_age", "mu_f", "mu_m", "phi_mu_F_ar1_year", "future_parameter", NA
  )
  d <- data.frame(par = par, est = c(1e6, 5e5, rep(.1, length(par) - 2)))
  groups <- tinyAM:::.fixed_parameter_groups(d)
  expect_equal(sum(lengths(lapply(groups, `[[`, "par"))), nrow(d))
  expect_setequal(groups[["Initial abundance"]]$par, c("r0", "n0"))
  expect_setequal(groups[["Process SDs"]]$par, c("sd_f", "sd_mu_M_rw_year", "sd_q_iid_year"))
  expect_setequal(groups[["Observation SDs"]]$par, c("sd_catch", "sd_index"))
  expect_setequal(groups[["Catchability"]]$par, c("q", "logit_q"))
  expect_setequal(
    groups[["Catchability curves"]]$par,
    c("dq", "q_a50_logistic_age", "q_slope_logistic_age")
  )
  expect_true(all(vapply(
    groups[names(groups) != "Initial abundance"],
    function(x) all(x$est < 1), logical(1)
  )))
  expect_equal(nrow(groups[["Other"]]), 2L)
  expect_length(tinyAM:::.fixed_parameter_groups(d[0, ]), 0L)
})

test_that("render_args must be a named list", {
  fits <- list(cod = evaluation_fit)
  expect_error(
    vis_tam(fits,
      output_file = tempfile(fileext = ".html"), open_file = FALSE,
      render_args = TRUE
    ),
    "must be a list"
  )

  expect_error(
    vis_tam(fits,
      output_file = tempfile(fileext = ".html"), open_file = FALSE,
      render_args = list(TRUE)
    ),
    "named list"
  )
})

test_that("vis_tam rejects unnamed or duplicated model lists", {
  unnamed <- list(evaluation_fit, evaluation_fit)
  duped <- structure(unnamed, names = c("cod", "cod"))

  expect_error(
    vis_tam(
      model_list = unnamed, output_file = tempfile(fileext = ".html"),
      open_file = FALSE, render_args = list(quiet = TRUE)
    ),
    "named list"
  )

  expect_error(
    vis_tam(
      model_list = duped, output_file = tempfile(fileext = ".html"),
      open_file = FALSE, render_args = list(quiet = TRUE)
    ),
    "unique"
  )
})

test_that("vis_tam rejects mixed model inputs", {
  expect_error(
    vis_tam(evaluation_fit,
      model_list = list(cod = evaluation_fit),
      output_file = tempfile(fileext = ".html"), open_file = FALSE,
      render_args = list(quiet = TRUE)
    ),
    "Supply models either"
  )
})

test_that("vis_tam errors when supplied objects are not TAM fits", {
  fake <- list(bad = list(not = "a fit"))
  expect_error(
    vis_tam(
      model_list = fake,
      output_file = tempfile(fileext = ".html"), open_file = FALSE,
      render_args = list(quiet = TRUE)
    ),
    "All supplied models must be"
  )
})


test_that("reference-only dashboards permit missing yield comparisons", {
  skip_if(!rmarkdown::pandoc_available())
  reference <- structure(list(dat = N_dev$dat, pop = N_dev$pop,
    obs_pred = N_dev$obs_pred, fixed_par = N_dev$fixed_par[0, ],
    random_par = list()), class = c("tam_ref", "list"))
  reference$pop$total_yield <- reference$pop$total_yield_pred <- NULL
  reference$obs_pred <- lapply(reference$obs_pred, function(x) {
    for (name in intersect(c("pred", "sd", "std_res", "osa_res", "q"), names(x))) {
      x[[name]][] <- NA_real_
    }
    x
  })
  labels <- c('Survey "A"', 'P\u00eache $B$ & C [RV]')
  index <- reference$obs_pred$index[rep(1L, 8L), ]
  index$survey <- factor(rep(labels, each = 4L), levels = rev(labels))
  index$year <- rep(2010:2011, each = 2L, times = 2L)
  index$age <- rep(2:3, 4L)
  index$obs <- c(1:4, 10 * (1:4))
  index$is_proj <- FALSE
  reference$obs_pred$index <- index
  original <- reference
  file <- tempfile(fileext = ".html")
  on.exit(unlink(file), add = TRUE)
  expect_no_error(vis_tam(model_list = list(Official = reference),
    background = "Official outputs only; no tinyAM fit is available.",
    output_file = file, open_file = FALSE, render_args = list(quiet = TRUE)))
  expect_true(file.exists(file))
  html <- paste(dashboard_html(file), collapse = "\n")
  expect_match(html, "Observed-predicted yield comparison is unavailable", fixed = TRUE)
  expect_match(html, "Official outputs only", fixed = TRUE)
  expect_false(grepl("Annual trends for", html, fixed = TRUE))
  survey_page <- '<div id="survey-[0-9]+" class="section level1" data-navmenu="Surveys">'
  pages <- strsplit(html, survey_page)[[1L]][-1L]
  expect_length(pages, 2L)
  for (i in seq_along(labels)) {
    page <- strsplit(pages[i], '<h3>Index-at-age</h3>', fixed = TRUE)[[1L]][1L]
    heading <- htmltools::htmlEscape(labels[i], attribute = TRUE)
    expect_match(page, paste0("<h1>", heading, "</h1>"), fixed = TRUE)
    traces <- dashboard_plots_html(page)[[1L]]$data
    observed <- Filter(function(trace) identical(trace$name, "Observed"), traces)
    expect_equal(unlist(observed[[1L]]$y), c(3, 7) * c(1, 10)[i])
  }
  expect_false(grepl('id="background-tabs"', html, fixed = TRUE))
  expect_match(html, "Model structure is unavailable for a reporting reference", fixed = TRUE)
  expect_null(reference$opt)
  expect_null(reference$obj)
  expect_equal(nrow(reference$fixed_par), 0L)
  expect_length(reference$random_par, 0L)
  expect_identical(reference, original)
})

test_that("reference-only dashboards retain supplied parameters with sparse data", {
  skip_if(!rmarkdown::pandoc_available())
  years <- 2000:2002
  annual <- data.frame(year = years, est = c(100, 150, 120), se = NA_real_,
    se_scale = NA_character_, lwr = NA_real_, upr = NA_real_, unit = "tonnes", is_proj = FALSE)
  surface <- expand.grid(year = years, age = 2:3)
  surface$est <- .2
  surface$unit <- "per year"
  surface$is_proj <- FALSE
  reference <- structure(list(
    dat = list(years = years, ages = 2:3, is_proj = rep(FALSE, 3), obs = NULL),
    pop = list(ssb = annual, recruitment = transform(annual, unit = "thousand fish")),
    obs_pred = list(), fixed_par = data.frame(par = "q", coef = "supplied survey",
      est = .4, se = .1, se_scale = "reported", lwr = .2, upr = .6),
    random_par = list()), class = c("tam_ref", "list"))
  # The fleet case also supplies mortality. Exercise mortality alone in extended runs.
  for (kind in c("none", "fleets", if (extended_tests) "mortality")) {
    reference$pop$F <- if (kind == "none") NULL else surface
    reference$obs_pred <- list()
    reference$dat$obs <- NULL
    if (kind == "fleets") {
      catch <- expand.grid(year = years, age = 2:3,
        fleet = c("Trawl", "Gillnet"), stringsAsFactors = FALSE)
      catch$obs <- 1
      catch$pred <- catch$sd <- catch$std_res <- catch$osa_res <- NA_real_
      catch$unit <- "thousand fish"
      catch$is_proj <- FALSE
      reference$obs_pred <- list(catch = catch)
      reference$dat$obs <- list(catch = catch[c("year", "age", "fleet", "obs", "unit")])
    }
    original <- reference
    file <- tempfile(fileext = ".html")
    expect_no_error(vis_tam(model_list = list(Official = reference),
      background = "Official outputs only; original observations are absent.",
      output_file = file, open_file = FALSE, render_args = list(quiet = TRUE)))
    expect_true(file.exists(file))
    html <- paste(dashboard_html(file), collapse = "\n")
    expect_match(html, "Population patterns are unavailable", fixed = TRUE)
    if (kind == "none") expect_match(html, "Mortality patterns are unavailable", fixed = TRUE)
    if (kind == "fleets") {
      expect_match(html, '<h1>Trawl</h1>', fixed = TRUE)
      expect_match(html, '<h1>Gillnet</h1>', fixed = TRUE)
      expect_match(html, '<h1>Aggregate fishery</h1>', fixed = TRUE)
      aggregate <- regexpr('id="fishery-aggregate"', html, fixed = TRUE)[1L]
      pages <- gregexpr('<div id="[^"]+" class="section level1"', html)[[1L]]
      aggregate_html <- substr(html, aggregate, min(pages[pages > aggregate]) - 1L)
      expect_match(aggregate_html, "Observed-predicted yield comparison is unavailable", fixed = TRUE)
      expect_false(grepl("Numbers-at-age|Residuals", aggregate_html))
    }
    expect_match(html, "Model structure is unavailable for a reporting reference", fixed = TRUE)
    traces <- unlist(lapply(dashboard_plots_html(html), `[[`, "data"), recursive = FALSE)
    parameter <- Filter(function(trace) identical(trace$mode, "markers") &&
      "q: supplied survey" %in% unlist(trace$y), traces)
    expect_length(parameter, 1L)
    expect_equal(as.numeric(unlist(parameter[[1L]]$x)), .4)
    expect_identical(reference, original)
    expect_length(reference$obs_pred, if (kind == "fleets") 1L else 0L)
    expect_null(reference$opt)
    unlink(file)
  }
})

dashboard_reference <- function(N_dev) {
  blank_values <- function(x, keys) {
    for (name in setdiff(names(x), keys)) x[[name]][] <- NA
    x
  }
  source_pop <- lapply(N_dev$pop, blank_values,
    keys = c("year", "age", "is_proj")
  )
  source_pop$ssb$est <- N_dev$pop$ssb$est * 1e-3 + 1
  source_pop$N$est <- N_dev$pop$N$est * 1e-3 + 1
  source_pop$F$est <- N_dev$pop$F$est + 0.1
  source_pop$ssb$unit <- "thousand tonnes"
  source_pop$N$unit <- "million fish"
  source_pop$recruitment$unit <- "million fish"
  source_pop$recruitment$notes <- rep(
    "Recruitment ages 3\u20138",
    nrow(source_pop$recruitment)
  )
  source_obs_pred <- N_dev$obs_pred
  source_obs_pred <- lapply(source_obs_pred, blank_values,
    keys = c(
      "year", "age", "survey", "fleet", "samp_time",
      "q_block", "q_key", "is_proj", "obs"
    )
  )
  source_obs_pred <- lapply(source_obs_pred, function(x) {
    x$osa_res <- NA_real_
    x
  })
  source <- N_dev
  source$call <- quote(database_to_tam_ref("fixture"))
  source$pop <- source_pop
  source$obs_pred <- source_obs_pred
  source$fixed_par <- blank_values(N_dev$fixed_par, c("par", "coef", "age"))
  source$random_par <- lapply(N_dev$random_par, blank_values,
    keys = c("par", "coef", "age", "year", "is_proj")
  )
  source$rep <- lapply(N_dev$rep, function(x) {
    x[] <- NA
    x
  })
  source$is_converged <- NA
  source$grad_tol <- NA_real_
  source$comparison_scales <- c(ssb = 1e-3, N = 1e-3, recruitment = 1e-3)
  class(source) <- c("tam_ref", "list")
  source
}

test_that("dashboard references retain their units and align model comparisons", {
  source <- dashboard_reference(N_dev)
  expect_equal(names(source$pop), names(N_dev$pop))
  expect_equal(names(source$rep), names(N_dev$rep))
  expect_equal(names(source$obs_pred), names(N_dev$obs_pred))
  expect_equal(source$random_par$log_f$year, N_dev$random_par$log_f$year)
  expect_true(all(is.na(source$random_par$log_f$est)))
  expect_equal(
    source$pop$N[c("year", "age", "is_proj")],
    N_dev$pop$N[c("year", "age", "is_proj")]
  )
  expect_true(all(is.finite(source$pop$N$est)))

  tabs <- tidy_tam(model_list = list(Assessment = source, tinyAM = N_dev))
  expect_true(all(c("Assessment", "tinyAM") %in% tabs$pop$ssb$model))
  expect_equal(tabs$pop$ssb$est[tabs$pop$ssb$model == "Assessment"], source$pop$ssb$est)
  expect_equal(
    tabs$pop$ssb$est[tabs$pop$ssb$model == "tinyAM"],
    N_dev$pop$ssb$est * 1e-3
  )
  expect_equal(unique(tabs$pop$ssb$unit), "thousand tonnes")
  ssb_plot <- plot_trend(tabs$pop$ssb, color = ~model, add_buttons = FALSE)
  ssb_traces <- plotly::plotly_build(ssb_plot)$x$data
  accepted_ssb <- Filter(
    function(trace) {
      identical(trace$mode, "lines") &&
        identical(trace$name, "Assessment") && is.null(trace$fill)
    },
    ssb_traces
  )
  expect_length(accepted_ssb, 1L)
  expect_equal(as.numeric(accepted_ssb[[1L]]$y), source$pop$ssb$est)
})

test_that("mixed dashboards show Background tabs, reference series and signed formula effects", {
  skip_if(!rmarkdown::pandoc_available())
  source <- dashboard_reference(N_dev)
  process <- update(evaluation_fit, silent = TRUE,
    index_settings = list(q_form = ~ q_block + rw(year, by = age, sd = .1) +
      ar1(year, by = q_block, sd = .1, phi = .6) + iid(age, sd = .1), sd_form = ~1),
    start_par = as.list(evaluation_fit$sdrep, "Estimate"))
  file <- tempfile(fileext = ".html")
  on.exit(unlink(file), add = TRUE)
  background <- c(
    "Assessment overview.", "",
    "### Assessment assumptions", "",
    "| Component | Official assessment | tinyAM representation | Reason |",
    "|---|---|---|---|",
    "| Years | 2000\u20132024 and ages are retained. | Same years | Common period |",
    "| Ages | 2\u201314 | Same ages | Retain the age range |",
    "| Weights and maturity | The assessment\u2019s year-age inputs | Original values | Preserve inputs |",
    "", "All assessment assumptions are included.", "",
    "### Source notes", "", "Reference notes are available."
  )
  Encoding(background) <- "unknown"
  expect_no_error(vis_tam(
    model_list = list(Assessment = source, tinyAM = N_dev, process = process),
    background = background,
    output_file = file, open_file = FALSE,
    render_args = list(quiet = TRUE)
  ))
  html <- dashboard_html(file)
  expect_true(any(grepl("Background", html, fixed = TRUE)))
  expect_true(any(grepl("Assessment assumptions", html, fixed = TRUE)))
  expect_true(any(grepl("ages are retained", html, fixed = TRUE)))
  expect_true(any(grepl('id="assessment-background"', html, fixed = TRUE)))
  first_page <- which(grepl('^<div id="[^"]+" class="section level1"', html))[1L]
  expect_match(html[first_page], 'id="assessment-background"', fixed = TRUE)
  background_tabs <- grep('id="background-tabs" class="section level2 tabset"', html, fixed = TRUE)
  preamble <- grep("<p>Assessment overview.</p>", html, fixed = TRUE)
  assumptions <- grep('id="assessment-assumptions" class="section level3"', html, fixed = TRUE)
  notes <- grep('id="source-notes" class="section level3"', html, fixed = TRUE)
  expect_true(all(diff(c(background_tabs, preamble, assumptions, notes)) > 0))
  expect_length(c(background_tabs, preamble, assumptions, notes), 4L)
  expect_true(any(grepl("Reference notes are available.", html, fixed = TRUE)))
  expect_true(any(grepl("<th>Component</th>", html, fixed = TRUE)))
  expect_true(any(grepl("<td>Years</td>", html, fixed = TRUE)))
  expect_true(any(grepl("2000\u20132024", html, fixed = TRUE)))
  expect_true(any(grepl("<td>Ages</td>", html, fixed = TRUE)))
  expect_true(any(grepl("<td>Weights and maturity</td>", html, fixed = TRUE)))
  expect_true(any(grepl("All assessment assumptions are included.", html, fixed = TRUE)))
  expect_true(any(grepl("<h1>Aggregate fishery</h1>", html, fixed = TRUE)))
  expect_true(any(grepl("<h1>Trends</h1>", html, fixed = TRUE)))
  expect_true(any(grepl("<h1>Fixed</h1>", html, fixed = TRUE)))
  expect_true(any(grepl("<h1>Random</h1>", html, fixed = TRUE)))
  expect_true(any(grepl("<h1>Inputs</h1>", html, fixed = TRUE)))
  expect_true(any(grepl("Spawning stock biomass", html, fixed = TRUE)))
  expect_true(any(grepl("Average F", html, fixed = TRUE)))
  expect_true(any(grepl("Average M", html, fixed = TRUE)))
  expect_true(any(grepl("Metrics-at-age", html, fixed = TRUE)))
  for (field in c("N", "F", "M")) {
    expect_true(any(grepl(paste0(">", field, "</th>"), html, fixed = TRUE)))
  }
  expect_false(any(grepl(".x</th>", html, fixed = TRUE)))
  expect_false(any(grepl(".y</th>", html, fixed = TRUE)))
  expect_true(any(grepl("Recruitment ages 3", html, fixed = TRUE)))
  expect_false(any(grepl("Comparing SAM and tinyAM", html, fixed = TRUE)))
  visible_html <- paste(html, collapse = "\n")
  plots <- dashboard_plots_html(visible_html)
  expect_formula_effect_plots(visible_html, plots)
  visible_html <- gsub("(?is)<(script|style)\\b.*?</\\1>", "", visible_html,
    perl = TRUE
  )
  # Missing diagnostics remain plot annotations, not prose above the plots.
  # The reference's separate model-structure pane explains its unavailable
  # specification; permit only that exact notice, retaining all panel checks.
  expect_false(grepl('class="tam-process-unavailable"', visible_html, fixed = TRUE))
  reference_notice <- paste0(
    '<p\\b[^>]*class="tam-model-unavailable"[^>]*>\\s*',
    'Model structure is unavailable for a reporting reference \\(tam_ref\\)\\.',
    '\\s*</p>'
  )
  notices <- regmatches(visible_html, gregexpr(reference_notice, visible_html, perl = TRUE))[[1L]]
  expect_length(notices, 1L)
  diagnostic_html <- gsub(reference_notice, "", visible_html, perl = TRUE)
  expect_false(grepl("unavailable", tolower(diagnostic_html), fixed = TRUE))
  expect_false(grepl("database_to_tam_ref", visible_html, fixed = TRUE))
  diagram_start <- grep('<div id="diagram" class="section level3">', html, fixed = TRUE)
  description_start <- grep('<div id="description" class="section level3">', html, fixed = TRUE)
  calls_start <- grep('<div id="function-calls" class="section level3">', html, fixed = TRUE)
  expect_length(diagram_start, 1L)
  expect_length(description_start, 1L)
  expect_length(calls_start, 1L)
  expect_true(all(diff(c(diagram_start, description_start, calls_start)) > 0))
  diagram <- paste(html[seq.int(diagram_start, description_start - 1L)], collapse = "\n")
  expect_match(diagram, '<svg class="tam-model-connectors"', fixed = TRUE)
  expect_match(diagram, '(?s)<section class="tam-model-card">.*?<math ', perl = TRUE)
  description <- paste(html[seq.int(description_start, calls_start - 1L)], collapse = "\n")
  expect_match(description, 'aria-label="Model for description"', fixed = TRUE)
  expect_match(description, '<option value="2" selected="selected">tinyAM</option>', fixed = TRUE)
  expect_match(description, "A reporting reference has no fitted tinyAM model to describe.", fixed = TRUE)
  expect_match(description, "<math ", fixed = TRUE)

  call_start <- regexpr('<div id="function-calls"', visible_html, fixed = TRUE)[[1L]]
  expect_gt(call_start, 0L)
  call_html <- regmatches(visible_html, regexpr(
    '(?s)<div id="function-calls".*?</table>',
    visible_html,
    perl = TRUE
  ))
  expect_true(grepl("<td\\b[^>]*>\\s*tinyAM\\s*</td>", call_html, perl = TRUE))
  expect_true(grepl("fit_tam(", call_html, fixed = TRUE))
  expect_false(grepl("<td\\b[^>]*>\\s*Assessment\\s*</td>", call_html, perl = TRUE))

  residuals <- dashboard_residuals(plots)
  expect_gt(length(residuals), 0L)
  for (plot in residuals) {
    expect_gt(length(plot$data), 0L)
    expect_true(any(is.finite(unlist(lapply(plot$data, `[[`, "y")))))
    expect_length(plot$frames, 0L)
  }
  for (metric in c("N", "F")) {
    comparisons <- Filter(function(plot) {
      identical(dashboard_metric(plot), metric)
    }, plots)
    expect_gt(length(comparisons), 0L)
    for (plot in comparisons) {
      traces <- c(plot$data, unlist(lapply(plot$frames, `[[`, "data"), recursive = FALSE))
      reference <- Filter(function(trace) {
        identical(trace$name, "Assessment") &&
          identical(trace$mode, "lines")
      }, traces)
      expect_gt(length(reference), 0L)
      expect_true(any(is.finite(unlist(lapply(reference, `[[`, "y")))))
    }
  }
})
