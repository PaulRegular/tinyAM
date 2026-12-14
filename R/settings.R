# Settings are merged by entry name; formulas and vectors remain whole values.
.settings_names <- c(
  "N_settings", "R_settings", "F_settings", "M_settings",
  "catch_settings", "index_settings", "proj_settings", "covariate_settings"
)

.settings_defaults <- function(name) {
  if (name == "proj_settings") {
    return(list(n_proj = NULL, n_mean = 3, F_mult = 1, catch = NULL))
  }
  eval(formals(prepare_tam)[[name]], envir = environment(prepare_tam))
}

.merge_settings <- function(base, changes, name) {
  if (name == "covariate_settings") {
    if (is.null(changes)) return(list())
    if (!is.list(changes) || (length(changes) && (is.null(names(changes)) ||
        anyNA(names(changes)) || any(!nzchar(names(changes))) || anyDuplicated(names(changes))))) {
      cli::cli_abort("Entries in covariate_settings must have unique, nonempty names.")
    }
    for (key in names(changes)) {
      value <- changes[[key]]
      if (!is.null(value) && (!is.list(value) || is.null(names(value)) || anyNA(names(value)) ||
          any(!nzchar(names(value))) || anyDuplicated(names(value)))) {
        cli::cli_abort("Covariate {.val {key}} settings must be a named list.")
      }
      if (is.null(value)) base[[key]] <- NULL else {
        entry <- base[[key]]
        if (is.null(entry)) entry <- list()
        entry[names(value)] <- value
        base[[key]] <- entry
      }
    }
    return(base)
  }
  if (name == "proj_settings" && is.null(changes)) {
    return(NULL)
  }
  if (!is.list(changes)) cli::cli_abort("{.arg {name}} must be a named list.")
  if (!length(changes)) {
    return(base)
  }
  keys <- names(changes)
  allowed <- names(.settings_defaults(name))
  if (is.null(keys) || anyNA(keys) || any(!nzchar(keys)) || anyDuplicated(keys)) {
    cli::cli_abort("Entries in {.arg {name}} must have unique, nonempty names.")
  }
  unknown <- setdiff(keys, allowed)
  if (length(unknown)) cli::cli_abort("Unknown {.arg {name}} setting(s): {paste(unknown, collapse = ', ')}.")
  if (is.null(base)) base <- .settings_defaults(name)
  if (name == "proj_settings") {
    controls <- intersect(keys, .model_feature_choices$projection_control)
    active <- controls[!vapply(changes[controls], is.null, logical(1))]
    if (length(active) > 1L) cli::cli_abort("Specify catch or F_mult, not both, in proj_settings.")
    if (length(active)) base[setdiff(.model_feature_choices$projection_control, active)] <- list(NULL)
  }
  base[keys] <- changes
  if (name == "proj_settings" && is.null(base$catch) && is.null(base$F_mult)) base$F_mult <- 1
  required <- switch(name,
    N_settings = c("process", "init"),
    R_settings = c("process", "init"),
    F_settings = "process",
    M_settings = "process",
    catch_settings = c("sd_form"),
    index_settings = c("sd_form", "q_form", "q_link"),
    proj_settings = c("n_proj", "n_mean")
  )
  missing <- required[vapply(base[required], is.null, logical(1))]
  if (length(missing)) cli::cli_abort("{.arg {name}} requires non-NULL {paste(missing, collapse = ', ')}.")
  if (name %in% c("N_settings", "F_settings", "M_settings") && is.null(base$sd_form)) base$sd_form <- ~1
  if (name == "proj_settings") {
    for (key in c("n_proj", "n_mean")) {
      value <- base[[key]]
      lower <- if (key == "n_proj") 0 else 1
      if (!is.numeric(value) || length(value) != 1L || !is.finite(value) ||
        value != trunc(value) || value < lower) {
        cli::cli_abort("{.arg proj_settings}${key} must be one integer at least {lower}.")
      }
    }
  }
  base
}

.complete_settings <- function(args) {
  for (name in .settings_names) {
    base <- if (name == "proj_settings") NULL else .settings_defaults(name)
    args[name] <- list(.merge_settings(base, args[[name]], name))
  }
  args
}

# Keep Usage synchronized with function formals, including optional projections.
.settings_usage <- function(name) {
  defaults <- formals(get(name))
  entries <- vapply(names(defaults), function(key) {
    if (identical(defaults[[key]], quote(expr = ))) {
      return(key)
    }
    # Allow for indentation and the last entry that deparse() finishes
    # after reaching its cutoff within a 78-column usage line.
    prefix <- paste0(key, " = ")
    value <- deparse(defaults[[key]], width.cutoff = 53L - nchar(prefix))
    paste0(prefix, paste(trimws(value, "right"), collapse = "\n"))
  }, character(1))
  paste(c(
    "@usage", paste0(name, "("),
    paste0("  ", entries, c(rep(",", length(entries) - 1L), "")), ")", "",
    "# Optional projections:",
    "# proj_settings = list(n_proj = 3, n_mean = 3, F_mult = 1, catch = NULL)"
  ), collapse = "\n")
}
