translate <- function(source) {
  years <- 1992:2023
  ages <- 0:11
  ibts_survey <- "Portuguese-Spanish IBTS"

  obs <- .database_to_tam_obs(
    source$assessment$assessment_id,
    source$inputs,
    years = years,
    ages = ages,
    surveys = ibts_survey,
    sampling_times = c("Portuguese-Spanish IBTS" = 0.8),
    assumptions = source$assumptions
  )

  obs$index <- obs$index[obs$index$age > 0 & obs$index$obs > 0, , drop = FALSE]
  obs$index$q_block <- factor(obs$index$age, levels = 1:11)
  obs$index$sd_block <- 1
  obs$index$relative_sd <- 0.30

  list(
    data = obs,
    years = years,
    ages = ages,
    N_settings = list(process = "iid", init = "exp"),
    R_settings = list(process = "iid", mu_form = ~ bh(ssb)),
    F_settings = list(process = "rw"),
    M_settings = list(
      process = "off",
      mu_form = NULL,
      mu_supplied = ~M_assumption
    ),
    catch_settings = list(sd_form = ~1),
    index_settings = list(
      q_form = ~0 + q_block,
      sd_form = ~0 + sd_block,
      sd_supplied = ~relative_sd
    )
  )
}

comparison <- function(source, spec) {
  comparison_outputs <- source$outputs
  comparison_aggregates <- "ssb"
  comparison_definitions <- list(
    recruitment = list(
      status = "approximate",
      definition = "Age-0 abundance in the same calendar year, reported in thousands of fish",
      reason = "The reported age matches; tinyAM uses an estimated Beverton-Holt curve and IID deviations instead of the source equilibrium initialization and stock-recruitment parameterization."
    ),
    ssb = list(
      status = "non_equivalent",
      definition = "Native Stock Synthesis SSB versus tinyAM start-year SSB",
      reason = "The source spawning-time calculation is not fully documented in the recovered files, and age-specific source abundance is unavailable for a common-definition calculation."
    ),
    F_bar = list(
      status = "non_equivalent",
      definition = "Source F over ages 1-10 versus tinyAM population-weighted F over ages 1-10",
      reason = "The annual age-specific source N and F values needed to recalculate a matching weighted mean are unavailable."
    )
  )
  list(
    comparison_outputs = comparison_outputs,
    comparison_aggregates = comparison_aggregates,
    comparison_definitions = comparison_definitions
  )
}
