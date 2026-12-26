## Observations ----
if (!exists("smith_sound", inherits = FALSE)) smith_sound <- TRUE
if (!exists("juveniles", inherits = FALSE)) juveniles <- FALSE
years <- 1968:2024
ages <- if (juveniles) 0:14 else 2:14
surveys <- "DFO fall RV survey"
inputs <- source$inputs
if (smith_sound) {
  surveys <- c(surveys, "Smith Sound acoustic survey")
  # Ages 0, 14, 15 and 16 have zero sample counts in every reported year.
  # Remove them before biomass conversion: no weights or q can be identified.
  smith_sample <- inputs$survey %in% "Smith Sound acoustic survey" &
    inputs$unit %in% "fish_sampled"
  stopifnot(all(inputs$value[smith_sample & inputs$age %in% c(0, 14:16)] == 0))
  inputs <- inputs[!(smith_sample & inputs$age %in% c(0, 14:16)), ]
}
if (juveniles) {
  surveys <- c(surveys, "Fleming juvenile survey", "Newman Sound juvenile survey")
}

obs <- database_to_tam_obs(
  source$assessment$assessment_id,
  inputs,
  years = years,
  ages = ages,
  surveys = surveys,
  sampling_times = c(
    "Fleming juvenile survey" = 9.5 / 12,
    "Newman Sound juvenile survey" = 9 / 12
  ),
  assumptions = source$assumptions
)

# Use the official assessment's median reported Mbar as the fixed baseline.
# This is a replication-oriented plug-in choice; tinyAM estimates deviations
# around this level because estimating both the M level and process was unstable.
obs$pop_covariates$M_assumption <- median(
  source$outputs$value[source$outputs$measure == "Mbar"],
  na.rm = TRUE
)

rv <- obs$index$survey == "DFO fall RV survey"
juvenile <- grepl("juvenile", obs$index$survey)
obs$index$q_key <- ifelse(
  obs$index$age <= 5,
  paste("RV age", obs$index$age),
  "RV age 6+"
)
obs$index$q_key[!rv] <- paste("Smith age", obs$index$age[!rv])
obs$index$q_key[juvenile] <- paste("juvenile age", obs$index$age[juvenile])
obs$index$q_key <- factor(obs$index$q_key)
obs$index$sd_key <- factor(ifelse(juvenile, "juvenile", obs$index$survey))
obs$index$smith_sound_q_key <- cut_ages(
  pmax(obs$index$age, 2), c(seq(2, 12, 2), 14)
)
levels(obs$index$smith_sound_q_key) <- paste("age", levels(obs$index$smith_sound_q_key))
# The RV formula applies the offshore-availability effect in years with >10 kt in Smith Sound.
obs$index$smith_sound_year <- as.integer(obs$index$year %in% 1995:2007)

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
  readLines("inst/translations/dfo/dfo_cod_2j3kl_2025.md", encoding = "UTF-8"),
  "", print_sources(source$assessment)
)

## Model ----
fit <- NULL
if (do_fit) {
  fit_stage <- "fit"
  fit_started <- Sys.time()
  fit <- tinyAM::fit_tam(
    data = obs,
    years = years,
    ages = ages,
    N_settings = list(process = "off", init = "exp"),
    F_settings = list(process = "rw", mu_form = NULL, mean_ages = 5:14),
    M_settings = list(
      process = "cor_ar1", mu_form = NULL, mu_supplied = ~ M_assumption, first_dev_year = 1984,
      age_breaks = c(3, 5, 7, 9, 11, 14), mean_ages = 5:14
    ),
    catch_settings = list(sd_form = ~ 1),
    index_settings = list(
      q_form = ~ q_key + tinyAM::for_survey(
        "DFO fall RV survey", ~ 0 + smith_sound_year:smith_sound_q_key
      ),
      sd_form = if (length(surveys) > 1L) ~ 0 + sd_key else ~ 1
    ),
    silent = silent
  )
}
