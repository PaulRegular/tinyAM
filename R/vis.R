#' Explore model fits in an HTML dashboard
#'
#' @inheritParams tidy_tam
#' @param model_list   A **named list** of fitted `tam_fit` objects or precomputed
#'                     reference objects of class `tam_ref`. Names label models.
#' @param output_file  Name of file to export using [rmarkdown::render()].
#'                     If `NULL`, a temporary HTML file is rendered.
#'                     The file opens in your browser only when `open_file = TRUE`.
#' @param open_file    Logical. Open rendered html file?
#' @param background Optional Markdown text shown on a Background dashboard page.
#' @param render_args  Named list of additional arguments passed to
#'                     [rmarkdown::render()].
#' @param model Exact model name in a `tam_retro` result. A single model is
#'   selected automatically; interactive sessions offer a chooser for several
#'   models. Scripts must specify a model when several are available.
#' @param ...          One or more tinyAM fits or reporting references.
#'                     Supply these or `model_list`, not both. When supplying models
#'                     through `...`, their object names are used to label models
#'                     (even when a single model is supplied).
#' @details
#' ### Inputs and navigation
#' Supply models through `...` or `model_list`, not both. Model names must be
#' unique. Reporting references can accompany fits, but cannot be refitted.
#' Pass additional [rmarkdown::render()] arguments in the named `render_args` list.
#' The required R packages are installed with tinyAM. Rendering also needs
#' Pandoc, included with RStudio or available from <https://pandoc.org/installing.html>.
#'
#' Supply `background` to describe assessment assumptions and translation choices.
#' Background opens first when present. Otherwise, Model structure opens first.
#' Model structure contains Diagram, Description and Function calls tabs.
#'
#' ### Fisheries and observation diagnostics
#' Fisheries has one page per catch fleet, followed by Aggregate fishery.
#' Fleet pages show yield, catch and F at age, and observation residuals.
#' Aggregate fishery compares total yield across models. Its catch-at-age and
#' residual plots show models fitted to aggregate catches; fleet residuals
#' remain on their respective fleet pages.
#'
#' Panels prefer state-sampled quantile residuals for fits with random effects.
#' Delta and Tweedie panels use quantiles and compare observed and predicted
#' annual numbers of zeros. Lognormal panels without usable sampled quantiles
#' start with standardized residuals. Retained OSA residuals are selectable;
#' gaps in partial calculations remain missing. Use [add_residuals()] to choose
#' a quantile method or retain OSA residuals.
#' `residual_seed` controls the observation diagnostic's Gaussian draw and
#' randomization at observed zeros.
#'
#' ### Parameters and population quantities
#' The Parameters menu has Fixed and Random pages. Fixed plots group similar
#' quantities and show initial abundance separately. Stock-recruit models add
#' parent-year pairs, median curves at reference covariates and conditional
#' recruitment predictions. See [tidy_recruitment()].
#'
#' The Random page separates Recruitment, N, F and M states from Process
#' deviations and Joint-sample residuals. Initial-abundance plots appear inside
#' N when available, followed by formula-effect tabs. Recruitment deviations
#' retain their sign. Shared M blocks remain distinct state blocks, rather
#' than being repeated as separate ages.
#' [plot_process_deviations()] and [plot_process_residuals()] reproduce these
#' diagnostics from a tidy result. Choose `component = "Recruitment"` or `"NFM"`.
#' Joint-sample bubbles have Process and Model menus. `process_seed` reproduces
#' the same Gaussian joint draw as [tidy_tam()].
#'
#' Age-year plots offer Annual trends (year axis, age selector) and Age profiles
#' (age axis, year selector). Each view retains its controls when switching.
#' F-at-age and M-at-age include available process means and their separate
#' confidence ribbons. Average F remains the population summary.
#' Use [plot_trend()] and [plot_obs_pred()] to reproduce ordinary plots, or
#' [plot_age_year()] for both orientations. The dashboard's F/M mean-overlay
#' styling is specified in `inst/rmd/vis_tam.Rmd`.
#'
#' Population patterns and Mortality patterns use [plot_matrix()] for age-year
#' heatmaps, surfaces and contours. Each metric uses shared ranges across models.
#' Log changes values, not year or age. Hover text retains natural units,
#' spawning definitions and projection labels. Unknown reference units and
#' unavailable cells remain missing.
#'
#' ### Measured annual covariates
#' Models with measured annual covariates add a Covariates menu. It shows
#' observations, fitted trajectories, measurement residuals and process
#' innovations for each declared series.
#'
#' ### Information criteria
#' Dashboards with two or more fitted models add Information criteria to the
#' Tables menu. Each comparison table uses models with identical observations
#' in their likelihoods. It gives marginal AIC, conditional AIC (cAIC), and
#' notes on availability and interpretation. Reference series and fits with
#' unique observation sets appear separately. See [information_criteria].
#'
#' ### Retrospectives and hindcasts
#' A `tam_retro` dashboard compares one model's successful peels with its
#' unpeeled reference. Background lists failed or missing attempts.
#' Hindcast forecasts remain visible, with origin and horizon in hover text.
#' A common projection separator is omitted when origins differ.
#' Rendering does not refit models or modify the result.
#' @return Used for its side effects: writes an HTML dashboard and optionally
#'   opens it in the browser. Supply `output_file` to retain a known file path.
#'
#' @eval paste(c("@examplesIf interactive()", readLines("inst/examples/example_fits.R"),
#'               "vis_tam(fits)"), collapse = "\n")
#'
#' @importFrom utils browseURL
#' @importFrom xfun embed_file
#' @importFrom flexdashboard flex_dashboard
#' @importFrom rmarkdown pandoc_available render
#'
#' @export
vis_tam <- function(..., model_list = NULL, interval = 0.95, output_file = NULL,
                    open_file = TRUE, background = NULL, render_args = list(), model = NULL,
                    process_seed = 123456L, residual_seed = NULL) {
  # Check before the retrospective method combines the text with its own notes.
  if (!is.null(background) && (!is.character(background) || !length(background) || anyNA(background))) {
    cli::cli_abort("{.arg background} must be NULL or Markdown text.")
  }
  first <- if (length(list(...))) list(...)[[1L]] else NULL
  UseMethod("vis_tam", first)
}

#' @rdname vis_tam
#' @export
vis_tam.default <- function(..., model_list = NULL, interval = 0.95, output_file = NULL,
                            open_file = TRUE, background = NULL, render_args = list(), model = NULL,
                            process_seed = 123456L, residual_seed = NULL) {
  dots <- list(...)
  dot_expr <- as.list(substitute(list(...)))[-1]
  if (any(vapply(c(dots, model_list), inherits, logical(1), "tam_retro"))) {
    cli::cli_abort("Supply one tam_retro object alone, without additional fits or model_list.")
  }
  if (!is.null(model)) cli::cli_abort("model is only used with a tam_retro result.")
  fits <- .dots_or_list(dots, dot_expr, model_list = model_list, list_arg_name = "model_list")$fits
  .render_vis_tam(fits, interval, output_file, open_file, background, render_args,
    process_seed = process_seed, residual_seed = residual_seed)
}

.retro_dashboard <- function(retro, model = NULL, is_interactive = interactive(),
                             choose = utils::select.list) {
  models <- names(retro$fits)
  if (is.null(model)) {
    if (length(models) == 1L) {
      model <- models
    } else {
      if (!is_interactive) cli::cli_abort(c(
        "Specify model: retrospective dashboards display one model at a time.",
        "i" = "Available models: {paste(models, collapse = ', ')}."
      ))
      cli::cli_inform("The dashboard displays one model at a time; select a model.")
      model <- choose(models, title = "Retrospective model")
      if (!length(model) || !nzchar(model)) return(NULL)
    }
  }
  if (!is.character(model) || length(model) != 1L || is.na(model) || !model %in% models) {
    cli::cli_abort("model must be one exact name: {paste(models, collapse = ', ')}.")
  }
  diagnostics <- retro$fold_diagnostics[retro$fold_diagnostics$model == model, , drop = FALSE]
  diagnostics <- diagnostics[order(!diagnostics$is_reference, -diagnostics$fold), , drop = FALSE]
  candidates <- retro$fits[[model]][as.character(diagnostics$fold)]
  keep <- !is.na(diagnostics$is_converged) & diagnostics$is_converged &
    vapply(candidates, inherits, logical(1), "tam_fit")
  if (!any(keep)) cli::cli_abort(c(
    "No successful fits are available for {model}.",
    "i" = "Inspect fold_diagnostics for errors and numerical failures."
  ))
  labels <- as.character(diagnostics$fold[keep])
  fits <- stats::setNames(candidates[keep], labels)
  origins <- stats::setNames(diagnostics$fold[keep], labels)
  omitted <- diagnostics[!keep, , drop = FALSE]
  background <- c("### Retrospective comparison", "",
    paste0("Model: **", .dashboard_label(model), "**. Traces show the full-data reference and successful peels."),
    paste0("Omitted attempts: **", nrow(omitted), "**."))
  if (!any(diagnostics$is_reference & keep)) background <- c(background, "The full-data reference is unavailable.")
  if (any(diagnostics$is_reference & keep)) background <- c(background,
    paste0("Full-data reference year: **", diagnostics$fold[diagnostics$is_reference & keep], "**."))
  if (nrow(omitted)) {
    reason <- omitted$error
    reason[is.na(reason) | !nzchar(reason)] <- "Missing fit or failed numerical checks; see fold_diagnostics."
    background <- c(background, "", paste0("- ", omitted$fold, ": ", gsub("[\r\n]+", " ", reason)))
  }
  list(fits = fits, origins = origins, background = background)
}

#' @rdname vis_tam
#' @export
vis_tam.tam_retro <- function(..., model_list = NULL, interval = 0.95, output_file = NULL,
                              open_file = TRUE, background = NULL, render_args = list(), model = NULL,
                              process_seed = 123456L, residual_seed = NULL) {
  dots <- list(...)
  if (length(dots) != 1L || !is.null(model_list)) {
    cli::cli_abort("Supply one tam_retro object alone, without additional fits or model_list.")
  }
  view <- .retro_dashboard(dots[[1L]], model)
  if (is.null(view)) return(invisible(NULL))
  .render_vis_tam(view$fits, interval, output_file, open_file,
    c(view$background, "", background), render_args, retro_origins = view$origins,
    process_seed = process_seed, residual_seed = residual_seed)
}

.retro_plot_metadata <- function(x, origins) {
  if (is.data.frame(x)) {
    if (all(c("model", "year") %in% names(x))) {
      x$fold <- unname(origins[as.character(x$model)])
      x$horizon <- pmax(0, x$year - x$fold)
    }
  } else if (is.list(x)) x[] <- lapply(x, .retro_plot_metadata, origins = origins)
  x
}

.render_vis_tam <- function(fits, interval, output_file, open_file, background,
                            render_args, retro_origins = NULL, process_seed = 123456L,
                            residual_seed = NULL) {
  .validate_interval(interval)
  process_seed <- .validate_process_seed(process_seed)
  if (!is.null(residual_seed)) residual_seed <- .observation_residual_seed(residual_seed)
  if (!is.logical(open_file) || length(open_file) != 1L || is.na(open_file)) {
    cli::cli_abort("{.arg open_file} must be TRUE or FALSE.")
  }
  if (!is.null(output_file) && (!is.character(output_file) || length(output_file) != 1L ||
      is.na(output_file) || !nzchar(trimws(output_file)) || dir.exists(output_file))) {
    cli::cli_abort("{.arg output_file} must be NULL or one file path.")
  }
  .validate_named_list(render_args, arg = "render_args", allow_empty = TRUE)
  reserved <- intersect(names(render_args), c("input", "output_file", "output_dir", "envir"))
  if (length(reserved)) {
    cli::cli_abort("{.fn vis_tam} supplies {.arg {reserved}}. Remove {?it/them} from {.arg render_args}.")
  }
  if (!pandoc_available()) {
    cli::cli_abort(c(
      "Pandoc is required to render a dashboard.",
      "i" = "RStudio includes Pandoc. Otherwise install it from https://pandoc.org/installing.html and make it available on PATH."
    ))
  }

  if (!is.null(background)) {
    unmarked_utf8 <- Encoding(background) == "unknown" & validUTF8(background)
    Encoding(background)[unmarked_utf8] <- "UTF-8"
    background <- paste(enc2utf8(background), collapse = "\n")
    if (!nzchar(trimws(background))) background <- NULL
  }

  # Knitr writes intermediates beside its input and resolves child files there.
  templates <- system.file("rmd", package = "tinyAM", mustWork = TRUE)
  render_dir <- tempfile("tinyAM-dashboard-")
  if (!dir.create(render_dir)) cli::cli_abort("Cannot create the temporary dashboard directory.")
  on.exit(unlink(render_dir, recursive = TRUE), add = TRUE)
  if (!file.copy(templates, render_dir, recursive = TRUE, copy.mode = FALSE)) {
    cli::cli_abort("Cannot copy the dashboard templates to the temporary directory.")
  }
  rmd_file <- file.path(render_dir, "rmd", "vis_tam.Rmd")
  # Resolve plotting functions through tinyAM without attaching packages.
  rmd_env <- new.env(parent = environment(vis_tam))
  rmd_env$fits <- fits
  rmd_env$interval <- interval
  rmd_env$process_seed <- process_seed
  rmd_env$residual_seed <- residual_seed
  rmd_env$background <- background
  rmd_env$retro_origins <- retro_origins

  if (is.null(output_file)) {
    output_file <- tempfile(pattern = "vis_tam_", fileext = ".html")
  }
  output_dir <- normalizePath(dirname(output_file), mustWork = FALSE)
  output_name <- basename(output_file)
  render_call <- c(
    list(
      input = rmd_file,
      output_file = output_name,
      output_dir = output_dir,
      envir = rmd_env
    ),
    render_args
  )
  do.call(render, render_call)

  if (open_file) utils::browseURL(output_file)
}

# Escape literal text only where Pandoc reads Markdown. Plots and CSVs use the original data.
.dashboard_label <- function(x) {
  x <- gsub("[\r\n]+", " ", x)
  x <- gsub("([[:punct:]])", r"(\\\1)", x, perl = TRUE)
  # Backslash escapes for brackets and parentheses start math in Pandoc.
  # A literal pipe would split a Markdown table cell.
  for (mark in c("(", ")", "[", "]", "|")) {
    x <- gsub(paste0("\\", mark), sprintf("&#%d;", utf8ToInt(mark)), x, fixed = TRUE)
  }
  x
}

.dashboard_table <- function(x, ...) {
  for (name in names(x)) {
    if (is.character(x[[name]]) || is.factor(x[[name]])) {
      x[[name]] <- .dashboard_label(x[[name]])
    }
  }
  knitr::kable(x, ...)
}

# Navigation and reported-yield preparation; plots remain public plot functions.
.fishery_pages <- function(catch) {
  fleet <- if(is.null(catch$fleet))character() else if(is.factor(catch$fleet))
    levels(droplevels(catch$fleet)) else unique(as.character(catch$fleet))
  fleet <- fleet[!is.na(fleet) & nzchar(fleet)]
  data.frame(title=c(fleet,"Aggregate fishery"),fleet=c(fleet,NA_character_),
    id=c(if(length(fleet))paste0("fishery-fleet-",seq_along(fleet)) else character(),"fishery-aggregate"),
    kind=c(rep("fleet",length(fleet)),"aggregate"),stringsAsFactors=FALSE)
}

.fleet_yield_data <- function(pop,fleet) {
  annual <- function(data,column) {
    if(!is.data.frame(data) || !all(c("fleet","year","model","est") %in% names(data)))return(NULL)
    data <- data[which(as.character(data$fleet) == fleet),,drop=FALSE]
    if(!nrow(data))return(NULL)
    groups <- split(seq_len(nrow(data)),paste(data$year,as.character(data$model),sep="\r"))
    do.call(rbind,lapply(groups,function(i) {
      d <- data[i,,drop=FALSE]
      out <- d[1L,intersect(c("year","model","unit","is_proj","fold","horizon"),names(d)),drop=FALSE]
      # Unknown references/all-missing years stay missing; genuine zeros remain.
      out[[column]] <- if(all(is.finite(d$est)))sum(d$est) else NA_real_
      if(column == "obs" && isTRUE(out$is_proj))out$obs <- NA_real_
      out
    }))
  }
  observed <- annual(pop$yield_by_fleet,"obs")
  predicted <- annual(pop$yield_pred_by_fleet,"pred")
  if(is.null(observed) && is.null(predicted))return(NULL)
  if(is.null(observed)) {predicted$obs <- NA_real_; return(predicted)}
  if(is.null(predicted)) {observed$pred <- NA_real_; return(observed)}
  out <- merge(observed,predicted,by=c("year","model"),all=TRUE,suffixes=c(".obs",".pred"))
  for(name in intersect(names(observed),names(predicted))) {
    if(name %in% c("year","model"))next
    a <- out[[paste0(name,".pred")]]; b <- out[[paste0(name,".obs")]]
    out[[name]] <- ifelse(is.na(a),b,a)
    out[[paste0(name,".pred")]] <- out[[paste0(name,".obs")]] <- NULL
  }
  out
}

.fixed_parameter_groups <- function(data) {
  if (!is.data.frame(data) || !nrow(data)) {
    return(list())
  }
  par <- data$par
  category <- rep("Other", nrow(data))
  category[grepl("^sd_", par)] <- "Process SDs"
  category[grepl("^sd_(q|mu_F|catch|index)_.*smooth_", par)] <- "Smoothing SDs"
  category[grepl("^sd_beta_", par)] <- "Process SD coefficients"
  category[par %in% c("sd_catch", "sd_index", "sd_catch_smooth_fixed", "sd_index_smooth_fixed")] <- "Observation SDs"
  category[par %in% c("y50_catch", "y50_index")] <- "Soft detection scales"
  category[par %in% c("gengamma_Q", "tweedie_power_catch", "tweedie_power_index")] <- "Observation shape"
  category[par %in% c("q", "logit_q", "q_power")] <- "Catchability"
  category[par %in% "dq" | grepl("^q_(a50|slope|peak|scale|smooth)_", par)] <- "Catchability curves"
  category[grepl("^mu_", par)] <- "Mortality means"
  category[par == "mu_n"] <- "Cohort means"
  category[par == "dmu_f" | grepl("^F_(a50|slope|peak|scale)_", par)] <- "Mortality means"
  category[grepl("^(phi_|rho_)", par)] <- "Correlations"
  category[par %in% c("rec_beta", "sr_alpha", "sr_beta")] <- "Recruitment"
  category[par %in% c("r0", "r_init", "n0")] <- "Initial abundance"
  category[par == "d_n0"] <- "Initial steps"
  category <- factor(category, levels = c(
    "Process SDs", "Smoothing SDs", "Process SD coefficients", "Observation SDs",
    "Soft detection scales", "Observation shape",
    "Catchability", "Catchability curves", "Mortality means", "Cohort means", "Correlations",
    "Recruitment", "Initial abundance", "Initial steps", "Other"
  ))
  split(data, category, drop = TRUE)
}

.formula_effect_label <- function(effect) {
  component <- unique(effect$component)
  if (component == "q") component <- "Catchability"
  if (component == "sd_catch") component <- "Catch SD"
  if (component == "sd_index") component <- "Survey SD"
  process <- switch(unique(effect$process),
    rw = "random walk",
    ar1 = "AR1",
    iid = "IID",
    smooth = "smooth"
  )
  variable <- unique(effect$variable)
  by <- unique(effect$by)
  if (!is.na(by)) variable <- paste(variable, "by", by)
  label <- paste0(component, " ", process, " (", gsub("_", " ", variable, fixed = TRUE), ")")
  scope <- intersect(if (any(effect$component %in% c("q","sd_index")))
    c("survey","fleet") else c("fleet","survey"),names(effect))
  if (length(scope)) {
    values <- unique(effect[[scope[1L]]]); values <- values[!is.na(values)]
    if (length(values) == 1L) label <- paste0(label," [",values,"]")
  }
  if (identical(process,"smooth")) {
    group <- unique(effect$group)
    shown <- unique(unlist(effect[scope],use.names=FALSE))
    if (length(group) == 1L && !is.na(group) && group != "all" && !group %in% shown) {
      label <- paste0(label," [",group,"]")
    }
  }
  label
}
