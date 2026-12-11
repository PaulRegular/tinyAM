# Run the Northern cod case study from the repository root:
# Rscript analysis/case_study/001_models.R
# Use the "dashboard" argument to build only the full-data fits and dashboard.
# Keep the chunk labels flush left so knitr can read the model calls.

fit_case_study_models <- function() {
## ---- scaa-model
  scaa <- fit_tam(
    cod_obs, years = 1983:2025, ages = 2:14,
    N_settings = list(process = "off", init = "exp"),
    R_settings = list(process = "off", mu_form = ~ factor(year)),
    F_settings = list(process = "off", mu_form = ~ factor(year) + factor(age)),
    M_settings = list(process = "off", mu_supplied = ~ I(0.3)),
    catch_settings = list(sd_form = ~ 1),
    index_settings = list(sd_form = ~ 1, q_form = ~ mono(q_block))
  )

## ---- sam-model
  sam <- update(
    scaa,
    N_settings = list(process = "iid", init = "latent"),
    R_settings = list(process = "rw", init = "latent", mu_form = NULL),
    F_settings = list(process = "cor_rw", mu_form = NULL)
  )

## ---- ncam-model
  ncam <- update(
    scaa,
    R_settings = list(process = "rw", mu_form = NULL),
    F_settings = list(process = "ar1", mu_form = ~ 1),
    M_settings = list(process = "ar1", age_breaks = c(2, 5, 8, 14))
  )

## ---- save-results
  list(scaa = scaa, sam = sam, ncam = ncam)
}

fit_case_study_hindcasts <- function(models) {
  scaa <- models$scaa
  sam <- models$sam
  ncam <- models$ncam
## ---- fit-hindcast
  hind <- fit_hindcast(scaa, sam, ncam, folds = 20)
## ---- hindcast-result
  hind
}

render_case_study_dashboard <- function(models, background, output_file) {
  scaa <- models$scaa
  sam <- models$sam
  ncam <- models$ncam
## ---- vis-tam
  vis_tam(scaa, sam, ncam, background = background,
          output_file = output_file, open_file = FALSE)
## ---- dashboard-result
  invisible(output_file)
}

# Read the same labeled calls used by the manuscript, without evaluating them.
case_study_code <- function(repo, label) {
  script <- readLines(file.path(repo, "analysis/case_study/001_models.R"),
                      warn = FALSE)
  markers <- grep("^\\s*## ---- [a-z-]+$", script, perl = TRUE)
  labels <- sub("^\\s*## ---- ", "", script[markers], perl = TRUE)
  index <- match(label, labels)
  if (is.na(index) || index == length(markers)) {
    cli::cli_abort("Unknown case study code label: {.val {label}}.")
  }
  lines <- script[seq.int(markers[index] + 1L, markers[index + 1L] - 1L)]
  # All calls are indented by two spaces inside their functions.
  sub("^  ", "", lines[seq_len(max(which(nzchar(trimws(lines)))))])
}

update_case_study_readme <- function(repo) {
  path <- file.path(repo, "README.md")
  readme <- readLines(path, warn = FALSE, encoding = "UTF-8")
  first <- match("<!-- northern-cod-example:start -->", readme)
  last <- match("<!-- northern-cod-example:end -->", readme)
  if (anyNA(c(first, last)) || last <= first + 1L) {
    cli::cli_abort("Could not find the Northern cod example in {.file README.md}.")
  }
  excerpt <- c("```r", "library(tinyAM)", "",
               case_study_code(repo, "scaa-model"), "",
               case_study_code(repo, "sam-model"), "",
               case_study_code(repo, "ncam-model"), "```")
  current <- readme[seq.int(first + 1L, last - 1L)]
  if (!identical(excerpt, current)) {
    writeLines(c(readme[seq_len(first)], excerpt, readme[last:length(readme)]), path,
               useBytes = TRUE)
  }
  invisible(path)
}

case_study_cache <- function(path, key, compute) {
  stored <- if (file.exists(path)) tryCatch(readRDS(path), error = function(e) NULL)
  if (identical(attr(stored, "case_study_key"), key)) {
    cli::cli_inform("Reusing {.file {basename(path)}}.")
    return(stored)
  }
  result <- compute
  attr(result, "case_study_key") <- key
  tmp <- tempfile(tmpdir = dirname(path))
  on.exit(unlink(tmp), add = TRUE)
  saveRDS(result, tmp)
  if (!file.rename(tmp, path)) {
    cli::cli_abort("Could not save the case study result to {.file {path}}.")
  }
  result
}

case_study_fit_key <- function(repo, data) {
  sources <- list.files(file.path(repo, "R"), "[.]R$", full.names = TRUE)
  # Presentation changes should not invalidate the numerical fits.
  sources <- sources[!grepl("^plot[-.]|^(vis|palette|model-diagram)[.]R$",
                             basename(sources))]
  data_hash <- tempfile()
  on.exit(unlink(data_hash), add = TRUE)
  saveRDS(data, data_hash, version = 2, compress = FALSE)
  list(
    models = lapply(c("scaa-model", "sam-model", "ncam-model"),
                    function(label) case_study_code(repo, label)),
    data = unname(tools::md5sum(data_hash)),
    sources = stats::setNames(lapply(sources, function(path) {
      # Ignore changes to comments, including help text in R source files.
      parse(path, keep.source = FALSE)
    }), basename(sources)),
    namespace = unname(tools::md5sum(file.path(repo, "NAMESPACE"))),
    runtime = c(platform = R.version$platform, R = as.character(getRversion()),
      vapply(c("RTMB", "TMB", "mgcv", "Matrix"),
             function(package) as.character(utils::packageVersion(package)), ""))
  )
}

run_case_study <- function(repo = ".", dashboard = TRUE, hindcast = TRUE,
                           workers = 1L) {
  repo <- normalizePath(repo, winslash = "/", mustWork = TRUE)
  pkgload::load_all(repo, quiet = TRUE, helpers = FALSE)
  data <- tinyAM::cod_obs
  case_dir <- file.path(repo, "analysis/case_study")
  out_dir <- file.path(case_dir, "outputs")
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  fit_key <- case_study_fit_key(repo, data)
  models <- case_study_cache(file.path(out_dir, "models.rds"),
                             fit_key, fit_case_study_models())
  checks <- vapply(models, function(fit) isTRUE(fit$is_converged), logical(1))
  if (!all(checks)) {
    cli::cli_warn("Inspect the numerical checks for {names(checks)[!checks]} in models.rds.")
  }

  dashboard_path <- NULL
  if (dashboard) {
    dashboard_path <- file.path(out_dir, "dashboard.html")
    background <- readLines(file.path(case_dir, "background.md"),
                            warn = FALSE, encoding = "UTF-8")
    render_case_study_dashboard(models, background, dashboard_path)
  }

  hind <- NULL
  if (hindcast) {
    # Parallel workers need an installed build of the same checkout.
    plan <- if (workers > 1L) future::tweak(future::multisession, workers = workers) else
      future::sequential
    old_plan <- future::plan(plan)
    on.exit(future::plan(old_plan), add = TRUE)
    hind_key <- list(fits = fit_key, code = case_study_code(repo, "fit-hindcast"))
    hind <- case_study_cache(file.path(out_dir, "hindcasts.rds"),
                             hind_key, fit_case_study_hindcasts(models))
  }
  invisible(list(models = models, hindcast = hind, dashboard = dashboard_path))
}

if (sys.nframe() == 0L) {
  args <- commandArgs(TRUE)
  if (!(length(args) == 0L || identical(args, "dashboard"))) {
    cli::cli_abort("Use {.code Rscript analysis/case_study/001_models.R [dashboard]}.")
  }
  script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
  repo <- dirname(dirname(dirname(normalizePath(script, mustWork = TRUE))))
  result <- run_case_study(repo, hindcast = !length(args))
  if (!is.null(result$hindcast)) print(result$hindcast)
}
