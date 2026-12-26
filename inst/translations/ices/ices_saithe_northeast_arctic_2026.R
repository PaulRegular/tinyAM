translate <- function(source) {
  years <- 1960:2025
  ages <- 3:12
  surveys <- c(
    "FLT13 Norwegian acoustic survey",
    "FLT14 Norwegian acoustic survey"
  )

  obs <- .database_to_tam_obs(
    source$assessment$assessment_id[[1]],
    source$inputs,
    years = years,
    ages = ages,
    surveys = surveys,
    assumptions = source$assumptions
  )

  obs$index$q_age <- factor(
    ifelse(obs$index$age <= 5, paste0("age", obs$index$age), "age6_7"),
    levels = c("age3", "age4", "age5", "age6_7")
  )
  obs$index$q_key <- interaction(obs$index$survey, obs$index$q_age,
    drop = TRUE, lex.order = TRUE
  )
  obs$index$relative_precision_weight[!is.finite(
    obs$index$relative_precision_weight
  )] <- 1
  obs$index$relative_sd <- 1 / sqrt(obs$index$relative_precision_weight)

  list(
    data = obs,
    years = years,
    ages = ages,
    N_settings = list(process = "iid", init = "latent"),
    R_settings = list(process = "iid", init = "latent", mu_form = ~ bh(ssb, lag = 3)),
    F_settings = list(process = "cor_rw", age_breaks = c(3:8, 13), mean_ages = 4:7),
    M_settings = list(
      process = "off", mu_form = NULL, mu_supplied = ~M_assumption
    ),
    catch_settings = list(sd_form = ~1),
    index_settings = list(
      q_form = ~0 + q_key,
      sd_form = ~0 + survey,
      sd_supplied = ~relative_sd,
      cor_str = stats::setNames("ar1", surveys[2])
    )
  )
}

comparison <- function(source, spec) {
  comparison_aggregates <- c("abundance", "biomass", "ssb")
  comparison_definitions <- list(
    abundance = list(
      status = "matched",
      definition = "Total abundance is the sum of N-at-age over ages 3-12+.",
      reason = "The total is derived from the official age-specific abundance surface and has no propagated uncertainty."
    ),
    biomass = list(
      status = "matched",
      definition = "Total stock biomass across ages 3-12+ using official stock weights.",
      reason = "The assessment and tinyAM use the same age range and stock-weight surface."
    ),
    ssb = list(
      status = "matched",
      definition = "Spawning-stock biomass at the beginning of the year using official abundance, stock weights and maturity.",
      reason = "The source model has zero fishing and natural mortality before spawning, so its SSB uses the same annual state and biological surfaces."
    ),
    recruitment = list(
      status = "matched",
      definition = "Age-3 recruitment in the same calendar year, in thousand fish.",
      reason = "Age and units match; tinyAM uses an estimated Beverton-Holt relationship with IID deviations."
    ),
    F_bar = list(
      status = "approximate",
      definition = "Fbar over ages 4-7.",
      reason = "The source reports an arithmetic mean while tinyAM reports an abundance-weighted mean."
    )
  )
  list(
    comparison_aggregates = comparison_aggregates,
    comparison_definitions = comparison_definitions
  )
}
