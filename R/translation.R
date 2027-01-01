#' Translate and fit a stock assessment from SAIO
#'
#' Inspect the available assessment recipes with `list_translations()`. Use
#' `translate_assessment()` to prepare editable [fit_tam()] arguments without
#' fitting a model. Use `fit_translation()` to fit a recipe or an edited
#' translation. Each recipe describes one version of a stock assessment.
#'
#' @param assessment_id One assessment identifier from `list_translations()`.
#'   For `fit_translation()`, this can also be a `tam_translation` object.
#' @param database Optional list returned by `saio::read_database()` for
#'   one assessment or the full database. Omit it to read local SAIO data.
#' @param database_dir Optional path to a local SAIO release. Defaults to
#'   the `SAIO_DATABASE_DIR` environment variable if set, then the saio
#'   default. Supply either a directory or a database.
#' @param tier Review tier, `"curated"` or `"preliminary"`. Listing includes both
#'   tiers by default. When supplying an ID, request preliminary assessments
#'   explicitly. A prepared translation already records its tier.
#' @param object,x A translation returned by `translate_assessment()`.
#' @param ... For `translate_assessment()`, named options specific to a recipe.
#'   For `update()` and `fit_translation()`, named changes to [fit_tam()]
#'   arguments. Unused when printing.
#'
#' @details
#' Install saio and run `saio::download_database()` once to obtain a local
#' release. No download occurs during translation or fitting. An existing
#' translation contains the observations, so fitting it needs no database.
#'
#' Each assessment ID occurs once. The package author (P. Regular) has
#' reviewed the curated entries. The preliminary translations were developed
#' using OpenAI's GPT-6 model and await author review.
#'
#' Use `!blocked` to select packaged recipes. A blocked assessment lacks
#' essential source information or a suitable model formulation. Check
#' coverage in your SAIO release and convergence with [check_tam()].
#'
#' The curated 2025 Northern cod recipe uses 1968-2024, ages 2-14, the fall
#' research vessel survey and Smith Sound acoustics. The median reported
#' natural mortality (Mbar) sets the baseline for annual deviations. This
#' uses official estimates from the full series. Reconsider that calibration
#' before withholding years for forecast evaluation.
#' To omit the Smith Sound index, set `smith_sound = FALSE` in
#' `translate_assessment()`. The recipe uses January stock weights for
#' biomass and midyear catch weights for yield.
#'
#' The 2015 scup recipe retains the four landings and discard series.
#' It applies 15% mortality to recreational discards. The age-7+ weight
#' uses the numbers caught before that adjustment.
#'
#' Western Baltic herring (2026) uses ages 0-5 with a 5+ group by default.
#' Set `plus_age = 4L` in `translate_assessment()` to use a 4+ group.
#'
#' For southern Gulf of St. Lawrence cod (2019), `fit_translation()` first
#' fits independent natural mortality deviations to initialize the random
#' walk. Supplying `start_par` or changing the mortality process skips this
#' step. Translation and editing alone never run the optimizer.
#'
#' Updating a translation merges supplied settings by name without fitting.
#' Direct assignment such as `x$F_settings <- list(process = "rw")` replaces
#' the whole group. Omitted entries then use [fit_tam()] defaults. Updating
#' a fitted model [refits it][update.tam_fit].
#'
#' @return `list_translations()` returns a data frame of registered recipes.
#'   `translate_assessment()` and `update()` on a translation return a named
#'   list of model arguments of class `tam_translation`. The
#'   `assessment_provenance` attribute describes the original recipe and
#'   data release. `fit_translation()` returns a `tam_fit` with this information
#'   in `assessment_provenance`. Printing returns the translation invisibly.
#'
#' @examples
#' subset(list_translations(), !blocked)
#' \dontrun{
#' id <- "dfo_cod_2j3kl_2025"
#' fit <- fit_translation(id)
#' check_tam(fit)
#'
#' cod <- translate_assessment(id)
#' cod$data
#' cod$index_settings
#' trial <- update(cod, N_settings = list(process = "iid"))
#' fit_trial <- fit_translation(trial)
#'
#' scup <- translate_assessment("nefsc_scup_2015")
#' unique(scup$data$catch$fleet)
#' haddock <- translate_assessment("ices_haddock_iceland_2026", tier = "preliminary")
#' }
#' @export
translate_assessment <- function(assessment_id, database = NULL, database_dir = NULL, ...,
                                 tier = "curated") {
  entry <- .translation_entry(assessment_id, tier)
  .prepare_translation(entry, .load_translation(entry), database, database_dir, ...)
}

.translation_entry <- function(assessment_id, tier) {
  tier <- match.arg(tier, c("curated", "preliminary"))
  registry <- list_translations()
  if (!is.character(assessment_id) || length(assessment_id) != 1L ||
      !assessment_id %in% registry$assessment_id) {
    cli::cli_abort("Choose one registered {.arg assessment_id} from {.fn list_translations}.")
  }
  entry <- registry[registry$assessment_id == assessment_id, ]
  if (entry$tier != tier) {
    cli::cli_abort("Assessment {.val {assessment_id}} is registered only in tier {.val {entry$tier}}. Specify that tier explicitly.")
  }
  entry
}

.translation_database <- function(assessment_id, database, database_dir) {
  if (!is.null(database) && !is.null(database_dir)) {
    cli::cli_abort("Supply either {.arg database} or {.arg database_dir}.")
  }
  if (is.null(database)) {
    if (!requireNamespace("saio", quietly = TRUE)) {
      cli::cli_abort("Install {.pkg saio} to read local data or supply {.arg database}.")
    }
    if (is.null(database_dir)) database_dir <- Sys.getenv("SAIO_DATABASE_DIR", unset = "")
    if (identical(database_dir, "")) database_dir <- NULL
    database <- saio::read_database(database_dir = database_dir,
      assessment_id = assessment_id,
      tables = c("assessments", "inputs", "assumptions", "outputs"))
  }
  database
}

.prepare_translation <- function(entry, recipe, database, database_dir = NULL, ...) {
  assessment_id <- entry$assessment_id
  translate <- recipe$translate
  recipe_options <- list(...)
  if (length(recipe_options) && (is.null(names(recipe_options)) || anyDuplicated(names(recipe_options)) ||
      !all(names(recipe_options) %in% setdiff(names(formals(translate)), "source")))) {
    cli::cli_abort("Supply unique named options supported by {.val {assessment_id}}.")
  }
  database <- .translation_database(assessment_id, database, database_dir)
  source <- .translation_record(database, assessment_id)
  .translation_spec(entry, source, database, recipe, ...)
}

.translation_spec <- function(entry, source, database, recipe, ...) {
  assessment_id <- entry$assessment_id
  args <- .complete_settings(recipe$translate(source, ...))
  attr(args, "warm_start") <- recipe$warm_start
  attr(args, "ssb_warning") <- recipe$ssb_warning
  attr(args, "assessment_provenance") <- list(
    assessment_id = assessment_id, stock = entry$stock, translation_tier = entry$tier,
    database_release = database$database_release, database_source = database$database_source,
    database_key = database$database_key,
    tinyAM_version = as.character(getNamespaceVersion("tinyAM")),
    recipe_options = list(...)
  )
  class(args) <- c("tam_translation", "list")
  args
}

#' @rdname translate_assessment
#' @export
list_translations <- function(tier = NULL) {
  path <- system.file("translations", "registry.csv", package = "tinyAM", mustWork = TRUE)
  .read_translation_registry(path, tier)
}

.translation_note <- function(entry) {
  path <- system.file("translations", entry$authority, paste0(entry$assessment_id, ".md"),
    package = "tinyAM")
  if (nzchar(path)) readLines(path, encoding = "UTF-8")
}

# Migrated notes mark the original diagnostic stage above the first paragraph.
# Keep the historical reason separate from the text shown in the dashboard.
.translation_block <- function(entry, abort = FALSE) {
  text <- paste(.translation_note(entry), collapse = "\n")
  parts <- strsplit(text, "\n\n", fixed = TRUE)[[1L]]
  if (length(parts) < 2L || !startsWith(parts[1L], "### ")) {
    cli::cli_abort("Supply a heading and reason for blocked assessment {.val {entry$assessment_id}}.")
  }
  first <- strsplit(parts[2L], "\n", fixed = TRUE)[[1L]]
  if (startsWith(first[1L], "<!-- stage: ")) {
    stage <- switch(first[1L],
      "<!-- stage: translation -->" = "translation",
      "<!-- stage: source_readiness -->" = "source_readiness",
      cli::cli_abort("Check the diagnostic stage for {.val {entry$assessment_id}}.")
    )
    reason <- paste(first[-1L], collapse = " ")
    if (!nzchar(reason)) cli::cli_abort("Supply a reason for blocking {.val {entry$assessment_id}}.")
    message <- "{reason}"
    text <- paste(parts[-2L], collapse = "\n\n")
  } else {
    # An unmarked note uses the standard source-readiness message.
    stage <- "source_readiness"
    message <- c(
      "Assessment {.val {entry$assessment_id}} is blocked with the current inputs and assumptions.",
      "i" = "{parts[2L]}")
    reason <- cli::format_error(message)
  }
  if (abort) cli::cli_abort(message, class = "tinyAM_source_blocked")
  list(stage = stage, reason = reason, background = strsplit(text, "\n", fixed = TRUE)[[1L]])
}

# The path comes only from the installed registry. Use a fresh environment
# with the package namespace as parent, even when called from another project.
.load_translation <- function(entry) {
  if (entry$blocked) .translation_block(entry, abort = TRUE)
  path <- system.file("translations", entry$authority, paste0(entry$assessment_id, ".R"),
    package = "tinyAM", mustWork = TRUE)
  env <- new.env(parent = environment(.load_translation))
  sys.source(path, envir = env)
  env
}

.translation_record <- function(database, id) {
  tables <- c("assessments", "inputs", "assumptions", "outputs")
  if (!is.list(database) || !all(tables %in% names(database))) {
    cli::cli_abort("Supply SAIO assessments, inputs, assumptions and outputs in {.arg database}.")
  }
  source <- lapply(database[tables], function(x) {
    if (!is.data.frame(x) || !"assessment_id" %in% names(x)) {
      cli::cli_abort("Each SAIO table must include {.field assessment_id}.")
    }
    x[x$assessment_id %in% id, , drop = FALSE]
  })
  if (nrow(source$assessments) != 1L) {
    cli::cli_abort("Expected exactly one assessment record for {.val {id}}.")
  }
  names(source)[1] <- "assessment"
  source$inputs <- .translation_inputs(source$inputs)
  source
}

#' @rdname translate_assessment
#' @export
print.tam_translation <- function(x, ...) {
  info <- attr(x, "assessment_provenance")
  cat("tinyAM translation for", info$stock, "\n")
  cat("Assessment", info$assessment_id, paste0("(", info$translation_tier, ")"), "\n")
  if (length(info$database_release)) cat("SAIO release", info$database_release, "\n")
  cat("Years", paste(range(x$years), collapse = "-"),
    "  Ages", paste(range(x$ages), collapse = "-"),
    "  Surveys", length(unique(x$data$index$survey)), "\n")
  cat("Processes   R", x$R_settings$process, "  N", x$N_settings$process,
    "  F", x$F_settings$process, "  M", x$M_settings$process, "\n")
  invisible(x)
}

#' @rdname translate_assessment
#' @export
update.tam_translation <- function(object, ...) {
  changes <- list(...)
  if (!length(changes)) return(object)
  if (is.null(names(changes)) || anyDuplicated(names(changes)) ||
      !all(names(changes) %in% names(formals(fit_tam)))) {
    cli::cli_abort("Supply unique named arguments of {.fn fit_tam}.")
  }
  args <- .complete_settings(object)
  for (name in names(changes)) {
    value <- changes[[name]]
    if (name %in% .settings_names) {
      value <- .merge_settings(args[[name]], value, name)
    }
    args[name] <- list(value)
  }
  args
}

#' @rdname translate_assessment
#' @export
fit_translation <- function(assessment_id, ..., database = NULL, database_dir = NULL,
                            tier = "curated") {
  if (inherits(assessment_id, "tam_translation")) {
    if (!missing(tier)) {
      cli::cli_abort("A translation already records its tier. Omit {.arg tier}.")
    }
    if (!is.null(database) || !is.null(database_dir)) {
      cli::cli_abort("A translation already contains its data. Omit the database arguments.")
    }
    spec <- assessment_id
  } else {
    spec <- translate_assessment(assessment_id, database, database_dir, tier = tier)
  }
  args <- stats::update(spec, ...)
  warm_start <- attr(args, "warm_start")
  if (is.function(warm_start) && is.null(args$start_par)) {
    changes <- warm_start(args)
    if (length(changes)) {
      initial <- do.call(stats::update, c(list(object = args), changes))
      args$start_par <- tryCatch({
        warm_fit <- do.call(fit_tam, unclass(initial))
        if (!isTRUE(warm_fit$is_converged)) cli::cli_abort("The preliminary fit did not converge.")
        as.list(warm_fit$sdrep, "Estimate")
      }, error = function(e) {
        cli::cli_abort("Could not initialize the assessment.", parent = e,
          class = "tinyAM_warm_start_failed")
      })
    }
  }
  fit <- do.call(fit_tam, unclass(args))
  fit$call <- match.call()
  fit$assessment_provenance <- attr(args, "assessment_provenance")
  ssb_warning <- attr(args, "ssb_warning")
  if (!is.null(ssb_warning) && any(!is.finite(fit$pop$ssb$upr))) {
    cli::cli_warn(ssb_warning, class = "tinyAM_ssb_uncertainty")
    attr(fit, "ssb_warning") <- ssb_warning
  }
  fit
}
