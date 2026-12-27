.database_head <- function(repo = ".") {
  value <- suppressWarnings(tryCatch(system2("git", c("-C", shQuote(repo),
    "rev-parse", "--verify", "HEAD"), stdout = TRUE, stderr = FALSE),
    error = function(e) character()))
  if (length(value) != 1L || !grepl("^[[:xdigit:]]{40}$", value)) return(NA_character_)
  value[[1]]
}

# Keep only the most recently read database in memory for repeated lookups.
if (!exists(".saio_read_cache", inherits = FALSE)) .saio_read_cache <- new.env(parent = emptyenv())

.saio_comparison_release <- "saio-2026-12-23-digitization"
.saio_tables <- c("stocks", "assessments", "assumptions", "inputs", "outputs")

.saio_release_source <- function(release = NULL, database_dir = NULL) {
  if (!requireNamespace("saio", quietly = TRUE)) {
    cli::cli_abort(c("Install the SAIO package to read the assessment database.",
      "i" = 'Run {.code pak::pak("PaulRegular/saio")} in R.'))
  }
  if (is.null(database_dir)) {
    database_dir <- Sys.getenv("SAIO_DATABASE_DIR")
    if (!nzchar(database_dir)) {
      if (is.null(release)) release <- .saio_comparison_release
      local_release <- file.path("analysis", "comp_assessments", "results", "saio", release)
      database_dir <- if (file.exists(file.path(local_release, "manifest.csv"))) {
        local_release
      } else {
        file.path(tools::R_user_dir("saio", "data"), "release")
      }
    }
  }
  if (!is.character(database_dir) || length(database_dir) != 1L || is.na(database_dir) ||
      !nzchar(database_dir)) {
    cli::cli_abort("{.arg database_dir} must be one non-empty directory path.")
  }
  database_dir <- normalizePath(database_dir, winslash = "/", mustWork = FALSE)
  path <- file.path(database_dir, "manifest.csv")
  if (!file.exists(path)) {
    cli::cli_abort(c("No SAIO release manifest found in {.path {database_dir}}.",
      "i" = "Run {.code saio::download_database()} or point {.envvar SAIO_DATABASE_DIR} to the downloaded files."))
  }
  lines <- readLines(path, warn = FALSE, encoding = "UTF-8")
  manifest <- tryCatch(read.csv(text = lines, colClasses = "character",
    check.names = FALSE), error = function(e) NULL)
  tag <- unique(manifest$release)
  if (length(tag) != 1L || is.na(tag) || !nzchar(tag)) {
    cli::cli_abort("Invalid release tag in SAIO manifest {.file {path}}.")
  }
  if (!is.null(release) && !identical(release, tag)) {
    cli::cli_abort(c("The selected SAIO folder contains release {.val {tag}}.",
      "i" = "Point {.arg database_dir} to the downloaded copy of {.val {release}}."))
  }

  # Keep the original Git manifest key for saved fits, including on Windows.
  bytes <- charToRaw(paste0(paste(lines, collapse = "\n"), "\n"))
  blob <- c(charToRaw(paste("blob", length(bytes))), as.raw(0L), bytes)
  key <- unclass(as.character(openssl::sha1(blob)))
  manifest_commits <- c(
    "4cc958a3e2f7b51cfaf432298898e0d468590866" = "a34e616df69ad40f34be8b536531d67514b614f4",
    "00dd3b63d9934f01425ad1fa678f751a539c827b" = "14e86b223f04c376486b610a625efd2f35a48130",
    "6cd9bb7d726447f70c9982c33258169156ee1133" = "8503c67e5561dcd939c810b958b1fe6a348964a6",
    "fe3ce23b392a8d9361c40d1bb8d53c0d3ce3c735" = "e3d9d3be886a7324bbff35f16ec1c3435f336112",
    "10063e04ce46ddb1c2a0f902549fd5f87af60d0b" = "507d6ac36f5e4cdc6d281824f24380c6d4497295"
  )
  list(database_dir = database_dir, release = tag, key = key,
    commit = unname(manifest_commits[key]), manifest = manifest)
}

read_database <- function(release = NULL, database_dir = NULL,
                          assessment_id = NULL, tables = .saio_tables) {
  if (!is.null(assessment_id)) .saio_assessment_id(assessment_id)
  source <- .saio_release_source(release, database_dir)
  if (!is.character(tables) || !length(tables) || anyDuplicated(tables) ||
      !all(tables %in% .saio_tables)) {
    cli::cli_abort("Choose from these SAIO tables: {.val {.saio_tables}}.")
  }
  files <- file.path(source$database_dir, c("manifest.csv", paste0(.saio_tables, ".csv.gz")))
  stamps <- c("size", "isdir", "mtime", "ctime")
  selection <- list(key = source$key, files = file.info(files)[, stamps, drop = FALSE])
  if (identical(selection, .saio_read_cache$selection)) {
    database <- .saio_read_cache$data
    if (!is.null(assessment_id)) {
      database <- .subset_saio_assessment(assessment_id, database)
    }
    return(database[c(tables, setdiff(names(database), .saio_tables))])
  }
  full <- is.null(assessment_id) && identical(tables, .saio_tables)
  if (full) .saio_read_cache$selection <- .saio_read_cache$data <- NULL
  database <- saio::read_database(database_dir = source$database_dir,
    assessment_id = assessment_id, tables = tables)
  if (!identical(database$database_release, source$release) ||
      !identical(selection$files, file.info(files)[, stamps, drop = FALSE])) {
    cli::cli_abort("The SAIO release files changed while being read. Verify the download and retry.")
  }
  if (is.null(assessment_id)) {
    expected <- source$manifest$rows[match(tables, source$manifest$table)]
    actual <- vapply(database[tables], nrow, integer(1L))
    wrong <- tables[actual != as.numeric(expected)]
    if (length(wrong)) {
      cli::cli_abort("SAIO table row counts differ from the release manifest: {.val {wrong}}.")
    }
  }
  database$database_source <- "saio"
  database$commit <- source$commit
  database$database_ref <- source$release
  database$database_key <- source$key
  database$database_selection <- "local_release"
  if (full) {
    .saio_read_cache$selection <- selection
    .saio_read_cache$data <- database
  }
  database
}

.saio_assessment_id <- function(assessment_id) {
  if (!is.character(assessment_id) || length(assessment_id) != 1L ||
      is.na(assessment_id) || !nzchar(assessment_id)) {
    cli::cli_abort("{.arg assessment_id} must be one non-empty assessment ID.")
  }
}

.subset_saio_assessment <- function(assessment_id, database) {
  if (!all(.saio_tables %in% names(database))) {
    cli::cli_abort("{.arg database} must contain all five SAIO tables.")
  }
  database$assessments <- database$assessments[
    which(database$assessments$assessment_id == assessment_id), , drop = FALSE]
  if (nrow(database$assessments) != 1L) {
    cli::cli_abort("The database must contain exactly one assessment with ID {.val {assessment_id}}.")
  }
  stock_id <- database$assessments$stock_id[[1L]]
  database$stocks <- database$stocks[
    which(database$stocks$stock_id == stock_id), , drop = FALSE]
  for (table in c("assumptions", "inputs", "outputs")) {
    database[[table]] <- database[[table]][
      which(database[[table]]$assessment_id == assessment_id), , drop = FALSE]
  }
  for (table in .saio_tables) rownames(database[[table]]) <- NULL
  database
}

read_assessment <- function(assessment_id, database = NULL) {
  .saio_assessment_id(assessment_id)
  tables <- if (is.null(database)) read_database(assessment_id = assessment_id) else
    .subset_saio_assessment(assessment_id, database)
  tables$inputs <- tinyAM:::.translation_inputs(tables$inputs)
  tables$assessment <- tables$assessments
  tables
}
