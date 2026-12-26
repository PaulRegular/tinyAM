## Observations ----
if (!exists("smith_sound", inherits = FALSE)) smith_sound <- TRUE
if (!exists("juveniles", inherits = FALSE)) juveniles <- FALSE
spec <- tinyAM::translate_assessment(source$assessment$assessment_id, database = source,
  smith_sound = smith_sound, juveniles = juveniles)
obs <- spec$data
years <- spec$years
ages <- spec$ages
surveys <- unique(obs$index$survey)

## Background and comparisons ----
comparison_scales <- c(Z_bar = 1)

background <- c(
  if (!smith_sound || juveniles) c(
    "### Sensitivity run", "",
    "This run changes the curated Northern cod model as follows.", "",
    if (!smith_sound) "- It excludes the Smith Sound acoustic index.",
    if (juveniles) paste(
      "- It extends the model to ages 0–14. The Fleming and Newman surveys share",
      "catchability by age. Survey times are approximate season midpoints",
      "(9.5/12 and 9/12). The model estimates fishing mortality at ages 0–1,",
      "where DFO fixes it at zero."
    ),
    ""
  ),
  translation_background(source)
)

## Model ----
fit <- NULL
if (do_fit) {
  fit_stage <- "fit"
  fit_started <- Sys.time()
  fit <- tinyAM::fit_translation(spec, silent = silent)
}
