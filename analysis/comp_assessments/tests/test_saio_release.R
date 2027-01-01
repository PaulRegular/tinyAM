pkgload::load_all(".", quiet = TRUE, export_all = FALSE)
source("analysis/comp_assessments/R/run_assessments.R")

# Exercise independent SAIO releases without touching the study's results.
local({
  original_wd <- getwd()
  original_database_dir <- Sys.getenv("SAIO_DATABASE_DIR", unset = NA_character_)
  on.exit({
    if (is.na(original_database_dir)) {
      Sys.unsetenv("SAIO_DATABASE_DIR")
    } else {
      Sys.setenv(SAIO_DATABASE_DIR = original_database_dir)
    }
  }, add = TRUE)
  Sys.unsetenv("SAIO_DATABASE_DIR")
  fixture <- tempfile("saio_release_")
  dir.create(fixture)
  on.exit({setwd(original_wd); unlink(fixture, recursive = TRUE)}, add = TRUE)
  relative_root <- file.path("analysis", "comp_assessments")
  setwd(fixture)

  stopifnot(requireNamespace("saio", quietly = TRUE), requireNamespace("openssl", quietly = TRUE))
  blocked_ids <- c("dfo_pop_bc_2023", "nefsc_cod_georges_bank_2024")
  release_ids <- c("002", "003")
  source_note <- 'Reported as "main series", then checked.\nReview appendix.'
  csv_bytes <- function(lines, eol) charToRaw(paste0(paste(lines, collapse = eol), eol))
  digest <- function(x) unclass(as.character(openssl::sha256(x)))
  write_gzip <- function(bytes, path) {
    connection <- gzfile(path, "wb")
    on.exit(close(connection))
    writeBin(bytes, connection)
  }
  write_release <- function(tag, destination, species, ids = blocked_ids) {
    dir.create(destination, recursive = TRUE)
    release_tables <- list(
      stocks = data.frame(stock_id = "001", scientific_name = species),
      assessments = data.frame(assessment_id = ids, stock_id = "001", is_current = c(FALSE, TRUE)),
      assumptions = data.frame(assessment_id = ids, component = "population", setting = "age_range",
        value = "03.00", source_reference = "fixture", notes = source_note),
      inputs = data.frame(assessment_id = ids, type = "ageing_error_sd", age = c(0.5, 1.5),
        value = c(0.15, 0.25), length_bin = c("25-40 cm", "20"), weight_bin = NA_real_),
      outputs = data.frame(assessment_id = ids, source_marker = species)
    )
    lines <- lapply(release_tables, function(table) capture.output(write.csv(table, row.names = FALSE)))
    # A release may omit trailing optional fields in individual input rows.
    lines$inputs[[2L]] <- sub(",NA$", "", lines$inputs[[2L]])
    csv <- lapply(lines, csv_bytes, eol = "\r\n")
    asset_names <- paste0(names(release_tables), ".csv.gz")
    files <- file.path(destination, asset_names)
    for (i in seq_along(files)) write_gzip(csv[[i]], files[[i]])
    assets <- lapply(files, function(path) readBin(path, "raw", n = file.size(path)))
    manifest <- data.frame(release = tag, schema_version = 1, table = names(release_tables),
      asset = asset_names, rows = vapply(release_tables, nrow, integer(1)),
      csv_bytes = lengths(csv), csv_sha256 = vapply(csv, digest, character(1)),
      asset_bytes = lengths(assets), asset_sha256 = vapply(assets, digest, character(1)))
    manifest_lines <- capture.output(write.csv(manifest, row.names = FALSE))
    # Match the CRLF release asset and LF manifest blob used by published comparisons.
    writeBin(csv_bytes(manifest_lines, "\r\n"), file.path(destination, "manifest.csv"))
    writeBin(csv_bytes(manifest_lines, "\n"), "manifest-lf.csv")
    system2("git", c("hash-object", "--no-filters", "manifest-lf.csv"), stdout = TRUE)[[1L]]
  }
  previous_tag <- "saio-2026-11-14-expansion"
  latest_tag <- "saio-2026-11-16-curation"
  previous_dir <- "previous data"
  latest_dir <- "current data"
  previous_blob <- write_release(previous_tag, previous_dir, "Earlier released species")
  manifest_blob <- write_release(latest_tag, latest_dir, "Current released species", release_ids)

  # The manuscript defaults to its published release. A selected folder takes precedence.
  paper_dir <- file.path(relative_root, "results", "saio", .saio_comparison_release)
  write_release(.saio_comparison_release, paper_dir, "Manuscript species")
  paper <- read_database()
  stopifnot(identical(paper$database_release, .saio_comparison_release),
            identical(paper$stocks$scientific_name, "Manuscript species"))

  Sys.setenv(SAIO_DATABASE_DIR = latest_dir)
  selected <- read_database(assessment_id = "002")
  latest <- read_database()
  stopifnot(identical(latest$stocks$scientific_name, "Current released species"),
    identical(latest$stocks$stock_id, "001"),
    identical(latest$assessments$stock_id, rep("001", 2L)),
    identical(latest$assessments$assessment_id, release_ids),
    identical(latest$inputs$assessment_id, release_ids),
    identical(latest$inputs$age, c(0.5, 1.5)),
    identical(latest$inputs$value, c(0.15, 0.25)),
    identical(latest$inputs$length_bin, c("25-40 cm", "20")),
    identical(read_assessment("002", latest)$inputs$length_bin, "25-40 cm"),
    identical(read_assessment("003", latest)$inputs$length_bin, 20L),
    identical(latest$assumptions$value, rep("03.00", 2L)),
    identical(gsub("\r\n", "\n", latest$assumptions$notes, fixed = TRUE), rep(source_note, 2L)),
    identical(latest$database_source, "saio"),
    identical(latest$database_selection, "local_release"),
    identical(latest$database_release, latest_tag),
    identical(latest$database_ref, latest_tag),
    identical(latest$commit, NA_character_),
    identical(latest$database_key, manifest_blob),
    identical(latest, read_database(release = latest_tag)),
    identical(.assessment_cache_key(), manifest_blob))
  stopifnot(identical(selected, read_database(assessment_id = "002")),
    identical(selected$assessments$assessment_id, "002"),
    identical(selected$stocks, latest$stocks),
    all(vapply(selected[c("assumptions", "inputs", "outputs")],
      function(table) identical(table$assessment_id, "002"), logical(1L))),
    identical(selected$database_key, manifest_blob))
  previous <- read_database(release = previous_tag, database_dir = previous_dir)
  stopifnot(identical(previous$stocks$scientific_name, "Earlier released species"),
    identical(previous$database_release, previous_tag),
    identical(previous$database_key, previous_blob),
    length(unique(vapply(list(latest, previous, paper), .assessment_cache_key, character(1)))) == 3L)
  testthat::expect_error(read_database(release = previous_tag), previous_tag, fixed = TRUE)
  Sys.setenv(SAIO_DATABASE_DIR = previous_dir)
  stopifnot(identical(previous, read_database(release = previous_tag)),
    identical(latest, read_database(database_dir = latest_dir)))
  Sys.setenv(SAIO_DATABASE_DIR = latest_dir)

  # Plotting needs only the small catalogue tables, even if inputs are absent.
  released_inputs <- file.path(latest_dir, "inputs.csv.gz")
  stopifnot(file.rename(released_inputs, paste0(released_inputs, ".saved")))
  catalogue <- read_database(tables = c("stocks", "assessments"))
  stopifnot(identical(catalogue$stocks, latest$stocks),
    identical(catalogue$assessments, latest$assessments),
    identical(catalogue$database_key, manifest_blob),
    !any(c("assumptions", "inputs", "outputs") %in% names(catalogue)))
  testthat::expect_error(read_database(), "inputs\\.csv\\.gz")
  stopifnot(file.rename(paste0(released_inputs, ".saved"), released_inputs))

  # The parsed table still has to match the manifest's declared row count.
  manifest_path <- file.path(latest_dir, "manifest.csv")
  manifest_bytes <- readBin(manifest_path, "raw", n = file.size(manifest_path))
  wrong_rows <- read.csv(manifest_path)
  wrong_rows$rows[wrong_rows$table == "stocks"] <- 2L
  write.csv(wrong_rows, manifest_path, row.names = FALSE)
  testthat::expect_error(read_database(tables = "stocks"), "row counts differ.*stocks")
  writeBin(manifest_bytes, manifest_path)

  # Exercise missing assets after a successful read and same-size tampering.
  stopifnot(identical(latest, read_database()))
  released_stocks <- file.path(latest_dir, "stocks.csv.gz")
  stopifnot(file.rename(released_stocks, paste0(released_stocks, ".saved")))
  testthat::expect_error(read_database(), "stocks\\.csv\\.gz")
  stopifnot(file.rename(paste0(released_stocks, ".saved"), released_stocks))
  size <- file.size(released_stocks)
  stamp <- file.mtime(released_stocks)
  corrupted <- readBin(released_stocks, "raw", n = size)
  corrupted[[20L]] <- as.raw(bitwXor(as.integer(corrupted[[20L]]), 1L))
  writeBin(corrupted, released_stocks)
  Sys.setFileTime(released_stocks, stamp + 2)
  stopifnot(file.size(released_stocks) == size)
  testthat::expect_error(read_database(), "[Cc]hecksum mismatch.*stocks\\.csv\\.gz")

  # Exercise the two tiers using the blocked records on both releases.
  id <- blocked_ids[1]
  other <- blocked_ids[2]
  curated <- run_assessments(database = previous, fit = FALSE, progress = FALSE, save_results = TRUE)
  preliminary <- run_assessments(database = previous, tier = "preliminary",
    fit = FALSE, progress = FALSE, save_results = TRUE)
  wrong_tier <- .run_assessment(id, previous, fit = FALSE, tier = "preliminary")
  stopifnot(identical(names(curated), id), identical(names(preliminary), other),
    curated[[id]]$diagnostics$status == "translation_failed",
    preliminary[[other]]$diagnostics$status == "source_readiness_failed",
    wrong_tier$diagnostics$status == "blocked_no_stock_spec", is.null(wrong_tier$obs),
    wrong_tier$diagnostics$translation_tier == "preliminary")
  checked <- .assessment_check_results_revision(.assessment_results("curated"), previous)
  trial <- .assessment_check_results_revision(.assessment_results("preliminary"), previous)
  stopifnot(identical(checked$assessment_id, id), checked$translation_tier == "curated",
    checked$database_key == previous_blob, checked$database_ref == previous_tag,
    identical(trial$assessment_id, other), trial$translation_tier == "preliminary")
  testthat::expect_error(run_assessments(other, previous, fit = FALSE, progress = FALSE),
    "Unknown or unregistered")
  testthat::expect_error(.assessment_result_tables(c(curated, preliminary), save_results = TRUE),
    "mixed translation tiers")
  testthat::expect_error(.assessment_check_results_revision(.assessment_results("curated"), paper),
    "another or unknown SAIO revision")
  paper_result <- .run_assessment(id, paper, fit = FALSE)
  testthat::expect_error(.assessment_result_tables(list(curated[[id]], paper_result), save_results = TRUE),
    "mixed SAIO revisions")

  # A different release must not pick up a prior fit or batch, even if copied.
  old_cache <- file.path(.assessment_results("curated"), "cache", previous_blob, id)
  stopifnot(identical(.assessment_cache(id, "curated", previous), old_cache),
    identical(.assessment_cache(id, "preliminary", previous),
      file.path(.assessment_results("preliminary"), "cache", previous_blob, id)))
  old_fit <- structure(list(assessment_provenance = list(database_key = previous_blob)), class = "tam_fit")
  .assessment_save_rds(old_fit, file.path(old_cache, "fit.rds"))
  .assessment_save_rds(curated, file.path(.assessment_cache_root("curated", previous), "assessment_runs.rds"))
  stopifnot(identical(.assessment_cached_fit(id, "curated", previous), old_fit),
    identical(.assessment_cached_runs("curated", previous), curated),
    is.null(.assessment_cached_fit(id, "curated", paper)),
    is.null(.assessment_cached_runs("curated", paper)))
  .assessment_save_rds(old_fit, file.path(.assessment_cache(id, "curated", paper), "fit.rds"))
  .assessment_save_rds(curated, file.path(.assessment_cache_root("curated", paper), "assessment_runs.rds"))
  testthat::expect_error(.assessment_cached_fit(id, "curated", paper), "lacks matching source provenance")
  testthat::expect_error(.assessment_cached_runs("curated", paper), "do not match the selected SAIO revision")

  # Dashboard indexes must separate tiers and identify historical sources.
  for (tier in c("curated", "preliminary")) {
    folder <- file.path(.assessment_results(tier), "dashboards")
    dir.create(folder, recursive = TRUE)
    writeLines("<html>Fixture</html>", file.path(folder, paste0(tier, "_only.html")))
    trial <- file.path(.assessment_results(tier), "cache", id, "experiments", "setup")
    dir.create(trial, recursive = TRUE)
    writeLines("<html>Retired setup</html>", file.path(trial, "dashboard.html"))
    for (database in list(previous, paper)) {
      cache <- .assessment_cache(id, tier, database)
      dir.create(cache, recursive = TRUE, showWarnings = FALSE)
      writeLines("<html>Cached dashboard</html>", file.path(cache, "dashboard.html"))
    }
    .index_assessment_dashboards(tier, paper)
  }
  curated_index <- readLines(file.path(.assessment_results("curated"), "index.html"))
  preliminary_index <- readLines(file.path(.assessment_results("preliminary"), "index.html"))
  stopifnot(any(grepl("curated_only.html", curated_index, fixed = TRUE)),
    !any(grepl("preliminary_only.html", curated_index, fixed = TRUE)),
    any(grepl("preliminary_only.html", preliminary_index, fixed = TRUE)),
    !any(grepl("curated_only.html", preliminary_index, fixed = TRUE)),
    any(grepl(paste0("selected source ", paper$database_key), curated_index, fixed = TRUE)),
    any(grepl(paste0("historical source ", previous_blob), curated_index, fixed = TRUE)),
    any(grepl("historical output; source revision unknown", curated_index, fixed = TRUE)),
    !any(grepl("/experiments/", curated_index, fixed = TRUE)),
    !any(grepl("/experiments/", preliminary_index, fixed = TRUE)))
})
cat("SAIO release, tier dispatch and cache provenance checks passed.\n")
