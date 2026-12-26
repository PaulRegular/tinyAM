translate <- function(source) {
  years <- 1982:2025
  ages <- 1:11
  assessment_id <- source$assessment$assessment_id[[1L]]
  surveys <- c("UK(E&W)-BTS-Q3", "UK(E&W)-YFS", "FR-YFS")

  inputs <- source$inputs
  index_measure <- inputs$type == "index" & inputs$measure == "numbers_at_age"
  index_rows <- inputs[index_measure, , drop = FALSE]
  index_rows$year <- as.integer(index_rows$year)
  index_rows$age <- as.integer(index_rows$age)
  index_rows$value <- as.numeric(index_rows$value)
  keep_index <- with(index_rows,
    (survey == "UK(E&W)-BTS-Q3" & year != 2022 &
      (year < 2010 | age >= 4)) |
      (survey == "UK(E&W)-YFS" & year %in% 1987:2006 & age == 1) |
      (survey == "FR-YFS" & year %in% 1987:2023 & age == 1)
  )
  index_rows <- index_rows[keep_index & is.finite(index_rows$value) & index_rows$value > 0, , drop = FALSE]
  inputs <- rbind(inputs[!index_measure, , drop = FALSE], index_rows)

  obs <- .database_to_tam_obs(
    assessment_id, inputs,
    years = years, ages = ages,
    surveys = surveys,
    sampling_times = c(
      "UK(E&W)-BTS-Q3" = 0.625,
      "UK(E&W)-YFS" = 0.625,
      "FR-YFS" = 0.625
    ),
    assumptions = source$assumptions
  )

  obs$catch$sd_block <- factor(ifelse(
    obs$catch$age == 1, "age_1",
    ifelse(obs$catch$age == 2, "age_2", "ages_3_plus")
  ))
  obs$index$q_block <- ifelse(
    obs$index$survey == "UK(E&W)-BTS-Q3" & obs$index$age >= 5,
    "ages_5_6", as.character(obs$index$age)
  )
  obs$index$q_key <- interaction(
    obs$index$survey, obs$index$q_block,
    drop = TRUE, lex.order = TRUE
  )
  obs$index$sd_block <- ifelse(
    obs$index$survey == "UK(E&W)-BTS-Q3",
    ifelse(obs$index$age == 1, "BTS_age_1",
      ifelse(obs$index$age == 2, "BTS_age_2", "BTS_ages_3_6")),
    obs$index$survey
  )
  obs$maturity$spawn_time <- 0
  N_settings <- list(process = "iid", init = "latent")
  R_settings <- list(process = "rw", init = "latent")
  F_settings <- list(process = "rw", mu_form = NULL, age_breaks = c(1:6, 8, 10, 12), mean_ages = 3:7)
  M_settings <- list(process = "off", mu_form = NULL, mu_supplied = ~M_assumption)
  catch_settings <- list(sd_form = ~0 + sd_block)
  index_settings <- list(q_form = ~0 + q_key, sd_form = ~0 + sd_block,
    cor_str = stats::setNames("ar1", surveys[1]))

  list(
    data = obs, years = years, ages = ages,
    N_settings = N_settings, R_settings = R_settings,
    F_settings = F_settings, M_settings = M_settings,
    catch_settings = catch_settings, index_settings = index_settings
  )
}

comparison <- function(source, spec) {
  inputs <- source$inputs
  comparison_outputs <- source$outputs
  source_n <- comparison_outputs[
    comparison_outputs$type == "population" &
      comparison_outputs$measure == "numbers_at_age", , drop = FALSE
  ]
  source_weight <- inputs[
    inputs$type == "weight" & inputs$measure == "weight_at_age", , drop = FALSE
  ]
  source_maturity <- inputs[
    inputs$type == "maturity" & inputs$measure == "maturity_at_age", , drop = FALSE
  ]
  ssb_at_age <- comparison_outputs[
    comparison_outputs$type == "biomass" &
      comparison_outputs$measure == "mature_biomass_at_age", , drop = FALSE
  ]
  key <- function(x) paste(x$year, x$age, sep = "\r")
  n_index <- match(key(ssb_at_age), key(source_n))
  w_index <- match(key(ssb_at_age), key(source_weight))
  m_index <- match(as.character(ssb_at_age$age), as.character(source_maturity$age))
  if (anyNA(c(n_index, w_index, m_index))) {
    cli::cli_abort("Official N, weight, and maturity do not cover the SSB-at-age comparison grid.")
  }
  ssb_at_age$value <- source_n$value[n_index] *
    source_weight$value[w_index] * source_maturity$value[m_index]
  ssb_at_age$se <- ssb_at_age$lwr <- ssb_at_age$upr <- NA_real_
  ssb_at_age$source_type <- "derived_source_output"
  ssb_at_age$source_reference <- paste(unique(c(
    source_n$source_reference, source_weight$source_reference,
    source_maturity$source_reference
  )), collapse = "; ")
  ssb_at_age$notes <- paste(
    "Analysis-only SSB-at-age derived as official N-at-age × stock weight-at-age × maturity.",
    "It replaces Table 17.19 only in this comparison because its 2021–2025 age values do not sum to reported annual SSB.",
    "No age-specific uncertainty is available."
  )
  comparison_outputs <- rbind(
    comparison_outputs[!(
      comparison_outputs$type == "biomass" &
        comparison_outputs$measure == "mature_biomass_at_age"
    ), , drop = FALSE],
    ssb_at_age
  )

  comparison_aggregates <- c("abundance", "biomass", "ssb", "F_bar")
  comparison_definitions <- list(
    abundance = list(
      status = "matched",
      definition = "Total abundance summed over ages 1–11+.",
      reason = "Derived from the reported N-at-age over the full modeled age range; uncertainty is unavailable."
    ),
    biomass = list(
      status = "matched",
      definition = "Total biomass from N-at-age and annual stock weight-at-age over ages 1–11+.",
      reason = "The database total is derived from those same inputs and has no uncertainty estimate."
    ),
    ssb = list(
      status = "matched",
      definition = "Start-of-year mature biomass from N-at-age, stock weight-at-age, and maturity over ages 1–11+.",
      reason = "These source inputs reproduce reported annual SSB within 0.02%. The age-specific table is replaced in the comparison by the same calculation because its 2021–2025 values do not sum to annual SSB."
    ),
    recruitment = list(
      status = "matched",
      definition = "Same-year abundance at age 1, in thousand fish.",
      reason = "The source recruitment age and units match; population process assumptions differ."
    ),
    F_bar = list(
      status = "approximate",
      definition = "Common population-weighted F over ages 3–7.",
      reason = "ICES reports the arithmetic mean over ages 3–7; the dashboard recalculates the source series using N weights to match tinyAM's definition."
    ),
    M = list(
      status = "approximate",
      definition = "Fixed natural mortality input of 0.1 per year at ages 1–11+.",
      reason = "This is an input consistency check, not an independently estimated M comparison."
    )
  )
  list(
    comparison_outputs = comparison_outputs,
    comparison_aggregates = comparison_aggregates,
    comparison_definitions = comparison_definitions
  )
}
