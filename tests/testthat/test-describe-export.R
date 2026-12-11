test_that("Markdown export validates the destination and preserves existing files", {
  directory <- withr::local_tempdir(pattern = "model exports ")
  file <- file.path(directory, "draft.md")
  markdown <- "# Fitted model\n\n$$N_{a,y} = N_{a-1,y-1} e^{-Z_{a-1,y-1}}$$"
  result <- .write_model_description(markdown, file, FALSE)
  expect_identical(basename(result), "draft.md")
  expect_identical(paste(readLines(result), collapse = "\n"), markdown)
  expect_error(.write_model_description("new contents", file, FALSE), "already exists")
  expect_identical(paste(readLines(result), collapse = "\n"), markdown)
  .write_model_description("new contents", file, TRUE)
  expect_identical(readLines(result), "new contents")
  expect_error(.write_model_description(markdown, file.path(directory, "draft.html"), FALSE),
               "output path")
  expect_error(.write_model_description(markdown, file, NA), "overwrite")
})

test_that("Word export uses one-inch margins and preserves editable equations", {
  skip_if(!rmarkdown::pandoc_available())
  directory <- withr::local_tempdir(pattern = "word model export ")
  file <- file.path(directory, "model report.docx")
  result <- .write_model_description("# P\u00eache\n\n$$F_{a,y} = F_y s_a$$", file, FALSE)
  entry <- utils::unzip(result, files = "word/document.xml", exdir = directory)
  document <- paste(readLines(entry, encoding = "UTF-8", warn = FALSE), collapse = "")
  expect_match(document, "<m:oMath>", fixed = TRUE)
  expect_match(document, "P\u00eache", fixed = TRUE)
  margins <- regmatches(document, regexpr("<w:pgMar[^>]+>", document))
  for (edge in c("top", "right", "bottom", "left")) {
    expect_match(margins, paste0('w:', edge, '="1440"'), fixed = TRUE)
  }
})

test_that("failed conversion preserves an existing export and cleans up staging", {
  testthat::local_mocked_bindings(pandoc_available = function(...) TRUE,
                                 .package = "rmarkdown")
  testthat::local_mocked_bindings(
    .model_description_convert = function(markdown, output, ...) {
      writeLines("partial", output)
      stop("conversion failed")
    })
  directory <- withr::local_tempdir(pattern = "failed model export ")
  file <- file.path(directory, "draft.docx")
  writeLines("previous document", file)
  expect_error(.write_model_description("new contents", file, TRUE), "Could not render")
  expect_identical(readLines(file), "previous document")
  expect_identical(list.files(directory), "draft.docx")
})

test_that("exports give a clear message when the rendering tools are missing", {
  directory <- withr::local_tempdir()
  testthat::local_mocked_bindings(pandoc_available = function(...) FALSE,
                                 .package = "rmarkdown")
  expect_error(.write_model_description("test", file.path(directory, "draft.docx"), FALSE),
               "Install Pandoc")
  testthat::local_mocked_bindings(pandoc_available = function(...) TRUE,
                                 .package = "rmarkdown")
  withr::local_envvar(c(PATH = ""))
  expect_error(.write_model_description("test", file.path(directory, "draft.pdf"), FALSE),
               "Install XeLaTeX")
  expect_length(list.files(directory), 0L)
})
