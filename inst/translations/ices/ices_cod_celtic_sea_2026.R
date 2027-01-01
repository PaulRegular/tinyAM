translate <- function(source) {
  years <- 1980:2025
  ages <- 1:7
  assessment_id <- source$assessment$assessment_id[[1]]

  inputs <- source$inputs
  inputs$value <- suppressWarnings(as.numeric(as.character(inputs$value)))
  inputs <- inputs[!(inputs$type == "catch" &
    inputs$measure == "numbers_at_age" & is.na(inputs$value)), , drop = FALSE]
  inputs <- inputs[!(inputs$type == "index" &
    inputs$survey == "VAST_IGFS_EVHOE" &
    (is.na(inputs$value) | inputs$value <= 0)), , drop = FALSE]

  obs <- .database_to_tam_obs(
    assessment_id,
    inputs,
    years = years,
    ages = ages,
    surveys = "VAST_IGFS_EVHOE",
    sampling_times = c(VAST_IGFS_EVHOE = 0.855),
    assumptions = source$assumptions
  )

  obs$catch$obs_sd_group <- factor(ifelse(
    obs$catch$age == 1, "age1",
    ifelse(obs$catch$age == 2, "age2", "age3plus")
  ), levels = c("age1", "age2", "age3plus"))
  obs$index$q_key <- factor(paste0("age", obs$index$age), levels = paste0("age", 1:3))
  obs$index$obs_sd_group <- factor("VAST", levels = "VAST")

  fraction_surface <- function(measure) {
    x <- source$inputs[
      source$inputs$type == "biology" & source$inputs$measure == measure,
      c("year", "age", "value")
    ]
    x$year <- as.integer(x$year)
    x$age <- as.integer(x$age)
    x$value <- as.numeric(x$value)
    x
  }

  key <- function(x) paste(x$year, x$age, sep = "\034")
  fraction_f <- fraction_surface("fraction_F_before_spawning")
  fraction_m <- fraction_surface("fraction_M_before_spawning")
  maturity_key <- key(obs$maturity)
  f_index <- match(maturity_key, key(fraction_f))
  m_index <- match(maturity_key, key(fraction_m))
  if (anyNA(f_index) || anyNA(m_index)) {
    cli::cli_abort("Spawning fractions do not cover the translated maturity surface.")
  }
  obs$maturity$spawn_time <- (fraction_f$value[f_index] + fraction_m$value[m_index]) / 2

  list(
    data = obs,
    years = years,
    ages = ages,
    N_settings = list(process = "iid", init = "latent"),
    R_settings = list(process = "rw", mu_form = NULL, init = "latent"),
    F_settings = list(process = "cor_rw", mu_form = NULL,
      age_breaks = c(1:6, 8), mean_ages = 2:5),
    M_settings = list(process = "off", mu_form = NULL, mu_supplied = ~M_assumption),
    catch_settings = list(sd_form = ~0 + obs_sd_group),
    index_settings = list(cor_str = "ar1", q_form = ~0 + q_key, sd_form = ~1)
  )
}

comparison <- function(source, spec) {
  comparison_aggregates <- c("abundance", "biomass", "ssb")
  comparison_definitions <- list(
    ssb = list(
      status = "matched",
      definition = "Native SAM SSB and tinyAM mature biomass use the same ages, stock weights, maturity and zero pre-spawning mortality fractions.",
      reason = "The fitted models differ, but their reported SSB calculation uses the same source biological surfaces and timing."
    ),
    biomass = list(
      status = "matched",
      definition = "Total stock biomass across ages 1-7+ using the source stock weights.",
      reason = "The SAM and tinyAM population estimates differ; the biomass definition and age range match."
    ),
    abundance = list(
      status = "matched",
      definition = "Total abundance is the sum of N-at-age over ages 1-7+.",
      reason = "The total is derived from the official SAM N-at-age table and has no propagated uncertainty."
    ),
    recruitment = list(
      status = "matched",
      definition = "Age-1 recruitment in the same calendar year, in thousand fish.",
      reason = "The age and units match; the recruitment-process and initial-state parameterizations differ."
    )
  )
  list(
    comparison_aggregates = comparison_aggregates,
    comparison_definitions = comparison_definitions
  )
}
