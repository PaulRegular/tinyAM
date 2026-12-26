# Keep the comparison scripts' original helper names. They can be sourced
# before tinyAM is attached, including in a clean worker session.
local({
  sys.source(file.path("R", "translation-helpers.R"), envir = environment())
  database_to_tam_obs <- .database_to_tam_obs
  database_to_tam_M <- .database_to_tam_M
  list2env(as.list(environment(), all.names = TRUE), envir = parent.env(environment()))

  # Resolve the package dependencies when the converter is called.
  .count_unit <- function(...) tinyAM:::.count_unit(...)
  as_tam_data <- function(...) tinyAM::as_tam_data(...)
})
