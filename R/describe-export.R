.write_model_description <- function(markdown, file, overwrite) {
  if (!is.character(file) || length(file) != 1L || is.na(file) || !nzchar(file)) {
    cli::cli_abort("{.arg file} must be one path.")
  }
  if (!is.logical(overwrite) || length(overwrite) != 1L || is.na(overwrite)) {
    cli::cli_abort("{.arg overwrite} must be TRUE or FALSE.")
  }
  file <- path.expand(file)
  extension <- tolower(tools::file_ext(file))
  if (!extension %in% c("md", "docx", "pdf")) {
    cli::cli_abort("Use a {.file .md}, {.file .docx}, or {.file .pdf} output path.")
  }
  if (!dir.exists(dirname(file))) {
    cli::cli_abort("The directory for {.file {file}} does not exist.")
  }
  file <- file.path(normalizePath(dirname(file), winslash = "/", mustWork = TRUE),
                    basename(file))
  if (dir.exists(file)) cli::cli_abort("{.file {file}} is a directory.")
  existing <- function() {
    if (file.exists(file) && !overwrite) {
      cli::cli_abort("{.file {file}} already exists. Use {.code overwrite = TRUE} to replace it.")
    }
  }
  existing()
  if (extension != "md" && !rmarkdown::pandoc_available()) {
    cli::cli_abort("Install Pandoc to export {.file {file}}. See {.url https://pandoc.org/installing.html}.")
  }
  if (extension == "pdf" && !nzchar(Sys.which("xelatex"))) {
    cli::cli_abort("Install XeLaTeX and add it to PATH to export PDF.")
  }

  staged <- tempfile(tmpdir = dirname(file), fileext = paste0(".", extension))
  on.exit(unlink(staged), add = TRUE)
  if (extension == "md") {
    writeLines(enc2utf8(markdown), staged, useBytes = TRUE)
  } else {
    options <- if (extension == "pdf") {
      c("--pdf-engine=xelatex", "--variable=geometry:margin=1in")
    } else {
      reference <- system.file("docx", "model-description.docx", package = "tinyAM",
                               mustWork = TRUE)
      c("--reference-doc", rmarkdown::pandoc_path_arg(reference))
    }
    tryCatch(.model_description_convert(
      markdown, staged, if (extension == "pdf") "latex" else "docx", options),
      error = function(error) cli::cli_abort(
        "Could not render the model description to {.file {file}}.", parent = error))
  }
  if (!file.exists(staged) || file.size(staged) == 0L) {
    cli::cli_abort("The export did not produce a file for {.file {file}}.")
  }
  existing()
  if (!suppressWarnings(file.rename(staged, file))) {
    cli::cli_abort("Could not save {.file {file}}. Check that the file is writable and closed.")
  }
  invisible(file)
}

.model_description_convert <- function(markdown, output, to, options = NULL) {
  input <- tempfile(fileext = ".md")
  on.exit(unlink(input))
  writeLines(enc2utf8(markdown), input, useBytes = TRUE)
  rmarkdown::pandoc_convert(input, to = to, from = "markdown", output = output,
                            options = options, verbose = FALSE)
}
