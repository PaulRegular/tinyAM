# From the repository root: Rscript cheatsheet/examples.R refresh
# The case study reuses its saved model fits. Rendering requires
# rmarkdown, ggplot2, rsvg, and XeLaTeX with DejaVu Sans Mono.

render_cheatsheet <- function(repo, results) {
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

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) > 1L || (length(args) && args != "refresh")) {
    cli::cli_abort("Run {.code Rscript cheatsheet/examples.R refresh}.")
  }
  script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
  repo <- dirname(dirname(normalizePath(script, winslash = "/")))
  source(file.path(repo, "analysis/case_study/001_models.R"), local = TRUE)
  results <- run_case_study(repo, dashboard = FALSE, hindcast = FALSE)
  render_cheatsheet(repo, results)
  update_case_study_readme(repo)
}
