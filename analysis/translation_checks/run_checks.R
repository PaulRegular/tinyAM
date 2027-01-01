# Read the SAIO release once. Each check gets its own local objects.
source("analysis/translation_checks/setup.R")

checks <- list.files(
  file.path("analysis/translation_checks", c("common", "recipes", "sources")),
  pattern = "[.]R$", full.names = TRUE, recursive = TRUE
)
for (check in checks) {
  message(check)
  sys.source(check, envir = new.env())
}
message(length(checks), " translation checks passed.")
