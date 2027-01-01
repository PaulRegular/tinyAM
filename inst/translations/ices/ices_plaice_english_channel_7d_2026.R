translate <- function(source) {
  years <- 1980:2025
  ages <- 1:7
  surveys <- c("UK BTS", "FR GFS")

  obs <- .database_to_tam_obs(
    source$assessment$assessment_id,
    source$inputs,
    years = years,
    ages = ages,
    surveys = surveys,
    assumptions = source$assumptions
  )
  obs$index$sd_block <- factor(obs$index$survey)
  obs$index$q_key <- interaction(
    obs$index$survey,
    pmin(obs$index$age, 5L),
    drop = TRUE,
    sep = "."
  )

  N_settings <- list(process = "iid", init = "latent")
  R_settings <- list(process = "rw", init = "latent")
  F_settings <- list(process = "cor_rw", mu_form = NULL, age_breaks = c(1:6, 8), mean_ages = 3:6)
  M_settings <- list(process = "off", mu_form = NULL, mu_supplied = ~M_assumption)
  catch_settings <- list(sd_form = ~1)
  index_settings <- list(q_form = ~0 + q_key, sd_form = ~0 + sd_block)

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
  comparison_aggregates <- "ssb"
  comparison_definitions <- list(
    F_bar = list(
      status = "non_equivalent",
      definition = "ICES SAG unweighted Fbar for ages 3-6; tinyAM reports abundance-weighted F over ages 3-6.",
      reason = "Official N-at-age and F-at-age are unavailable, so an ICES-weighted mean cannot be reconstructed."
    ),
    ssb = list(
      status = "matched",
      definition = "Reported aggregate SSB at start of year for ages 1-7; both use the same stock weights and maturity with no pre-spawning mortality.",
      reason = ""
    )
  )
  list(
    comparison_aggregates = comparison_aggregates,
    comparison_definitions = comparison_definitions
  )
}
