# From the repository root: Rscript cheatsheet/examples.R refresh
# The case study reuses its saved model fits. Rendering requires
# rmarkdown, ggplot2, rsvg, and XeLaTeX with DejaVu Sans Mono.

render_cheatsheet <- function(repo) {
  root <- file.path(repo, "cheatsheet")
  scratch <- tempfile("tinyAM-cheatsheet-")
  dir.create(scratch)
  on.exit(unlink(scratch, recursive = TRUE), add = TRUE)
  dir.create(file.path(scratch, "cache"))
  sources <- file.path(root, c("tinyAM_cheatsheet.Rmd", "header.tex"))
  if (!all(file.copy(sources, scratch))) {
    cli::cli_abort("Could not prepare the cheatsheet rendering directory.")
  }
  output <- rmarkdown::render(
    file.path(scratch, "tinyAM_cheatsheet.Rmd"), quiet = TRUE,
    params = list(repo = repo), envir = environment()
  )
  final <- file.path(root, "tinyAM_cheatsheet.pdf")
  if (!file.copy(output, final, overwrite = TRUE)) {
    cli::cli_abort("Could not update {.file {final}}. Close any open PDF and rerun the command.")
  }
  cli::cli_inform("Updated {.file {final}}.")
  invisible(final)
}

update_case_study_readme <- function(repo) {
  path <- file.path(repo, "README.md")
  readme <- readLines(path, warn = FALSE, encoding = "UTF-8")
  first <- match("<!-- northern-cod-example:start -->", readme)
  last <- match("<!-- northern-cod-example:end -->", readme)
  if (anyNA(c(first, last)) || last <= first + 1L) {
    cli::cli_abort("Could not find the Northern cod example in {.file README.md}.")
  }

  previous_code <- knitr::knit_code$get()
  on.exit(knitr::knit_code$restore(previous_code))
  knitr::read_chunk(file.path(repo, "analysis/case_study/001_models.R"))
  labels <- c("scaa-model", "sam-model", "ncam-model")
  calls <- lapply(labels, knitr::knit_code$get)
  if (any(lengths(calls) == 0L)) {
    cli::cli_abort("The Northern cod case study is missing a model code block.")
  }
  excerpt <- c("```r", "library(tinyAM)", "", calls[[1]], "", calls[[2]], "",
               calls[[3]], "```")
  current <- readme[seq.int(first + 1L, last - 1L)]
  if (!identical(excerpt, current)) {
    writeLines(c(readme[seq_len(first)], excerpt, readme[last:length(readme)]), path,
               useBytes = TRUE)
  }
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) > 1L || (length(args) && args != "refresh")) {
    cli::cli_abort("Run {.code Rscript cheatsheet/examples.R refresh}.")
  }
  script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
  repo <- dirname(dirname(normalizePath(script, winslash = "/")))
  render_cheatsheet(repo)
  update_case_study_readme(repo)
}
