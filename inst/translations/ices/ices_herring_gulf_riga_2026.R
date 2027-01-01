translate <- function(source) {
  years <- 1977:2025
  ages <- 0:8

  obs <- .database_to_tam_obs(
    source$assessment$assessment_id[[1]],
    source$inputs,
    years = years,
    ages = ages,
    surveys = "GRAHS",
    sampling_times = c(GRAHS = 0.675),
    assumptions = source$assumptions
  )

  obs$catch$obs_sd_group <- factor(ifelse(obs$catch$age == 0, "age0", "age1plus"))
  obs$index$q_key <- factor(ifelse(
    obs$index$age == 1, "age1",
    ifelse(obs$index$age == 2, "age2", "age3plus")
  ), levels = c("age1", "age2", "age3plus"))
  obs$index$obs_sd_group <- factor(ifelse(
    obs$index$age == 1, "age1",
    ifelse(obs$index$age == 8, "age8plus", "age2to7")
  ), levels = c("age1", "age2to7", "age8plus"))

  fraction_surface <- function(measure) {
    x <- source$inputs[
      source$inputs$type == "biology" & source$inputs$measure == measure,
      c("year", "age", "value")
    ]
    x$year <- as.integer(x$year)
    x$age <- as.integer(x$age)
    x
  }

  fraction_f <- fraction_surface("fraction_F_before_spawning")
  fraction_m <- fraction_surface("fraction_M_before_spawning")
  key <- function(x) paste(x$year, x$age, sep = "\034")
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
    N_settings = list(process = "iid", init = "exp"),
    R_settings = list(process = "rw", mu_form = NULL),
    F_settings = list(process = "cor_rw", mu_form = NULL,
      age_breaks = c(0:7, 9), mean_ages = 2:6,
      sd_form = ~ 0 + factor(ifelse(age %in% 2:4, 2, pmin(age, 7)))),
    M_settings = list(process = "off", mu_form = NULL, mu_supplied = ~M_assumption),
    catch_settings = list(sd_form = ~0 + obs_sd_group),
    index_settings = list(
      cor_str = "ar1",
      q_form = ~0 + q_key,
      sd_form = ~0 + obs_sd_group
    )
  )
}

comparison <- function(source, spec) {
  comparison_aggregates <- "ssb"
  comparison_definitions <- list(
    ssb = list(
      status = "approximate",
      definition = "Official N-at-age with common source weights and maturity, applying an effective within-year spawning fraction.",
      reason = "SAM applies separate F and M fractions before spawning; tinyAM has one spawning-time fraction for total mortality. The arithmetic mean of the source fractions is used."
    ),
    recruitment = list(
      status = "approximate",
      definition = "Age-0 recruitment in thousand fish over 1977-2025.",
      reason = "The age and units match, but tinyAM's recruitment and initial-state process treatment simplifies the SAM random-walk model."
    )
  )
  list(
    comparison_aggregates = comparison_aggregates,
    comparison_definitions = comparison_definitions
  )
}
