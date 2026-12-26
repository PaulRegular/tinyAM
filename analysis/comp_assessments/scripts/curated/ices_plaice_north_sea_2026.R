## Observations ----
spec <- tinyAM::translate_assessment(source$assessment$assessment_id, database = source)
obs <- spec$data
years <- spec$years
ages <- spec$ages
surveys <- unique(obs$index$survey)

## Background and comparisons ----
age_plus_group <- 10
background <- translation_background(source)

## Model ----
fit <- NULL
if (do_fit) {
  fit_stage <- "fit"
  fit_started <- Sys.time()
  fit <- tinyAM::fit_translation(spec, silent = silent)
}
