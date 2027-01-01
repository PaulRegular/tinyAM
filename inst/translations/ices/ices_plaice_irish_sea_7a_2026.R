translate <- function(source) {
  years <- 1981:2025
  ages <- 1:8
  surveys <- "UK BTS-Q3"

  obs <- .database_to_tam_obs(
    source$assessment$assessment_id,
    source$inputs,
    years = years,
    ages = ages,
    surveys = surveys,
    assumptions = source$assumptions
  )
  obs$index$q_key <- factor(obs$index$age, levels = 1:7)

  N_settings <- list(process = "iid", init = "latent")
  R_settings <- list(process = "rw", init = "latent")
  F_settings <- list(process = "cor_rw", mu_form = NULL, age_breaks = c(1:7, 9), mean_ages = 3:6)
  M_settings <- list(process = "off", mu_form = NULL, mu_supplied = ~M_assumption)
  catch_settings <- list(sd_form = ~1)
  index_settings <- list(q_form = ~0 + q_key, sd_form = ~1)

  list(
    data = obs,
    years = years,
    ages = ages,
    N_settings = N_settings,
    R_settings = R_settings,
    F_settings = F_settings,
    M_settings = M_settings,
    catch_settings = catch_settings,
    index_settings = index_settings
  )
}

comparison <- function(source, spec) {
  comparison_aggregates <- c("abundance", "ssb", "F_bar")
  comparison_definitions <- list(
    F_bar = list(
      status = "matched",
      definition = "Population-weighted mean F over ages 3-6, using each model's own numbers at age.",
      reason = "Recomputed from official N and F at age. The published Fbar is retained separately."
    ),
    abundance = list(
      status = "matched",
      definition = "Total abundance is the sum of N at ages 1-8+, in thousand fish.",
      reason = ""
    ),
    ssb = list(
      status = "matched",
      definition = "Start-of-year SSB uses the same stock weights, maturity, and zero pre-spawning mortality.",
      reason = ""
    )
  )
  list(
    comparison_aggregates = comparison_aggregates,
    comparison_definitions = comparison_definitions
  )
}
