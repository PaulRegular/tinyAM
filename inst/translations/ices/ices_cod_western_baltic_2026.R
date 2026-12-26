translate <- function(source) {
  years <- 1985:2023
  ages <- 1:7
  assessment_id <- source$assessment$assessment_id[[1]]
  surveys <- c("BITS Q1", "BITS Q4")

  obs <- .database_to_tam_obs(
    assessment_id,
    source$inputs,
    years = years,
    ages = ages,
    surveys = surveys,
    exclude_index_years = list("BITS Q1" = 1996:2000, "BITS Q4" = 1999:2000),
    assumptions = source$assumptions
  )

  obs$maturity$spawn_time <- 0
  obs$index <- obs$index[obs$index$age <= 3, , drop = FALSE]

  obs$index$q_key <- interaction(
    obs$index$survey, obs$index$age, drop = TRUE, lex.order = TRUE
  )
  obs$index$sd_block <- interaction(
    obs$index$survey,
    ifelse(obs$index$age == 1, "age1",
      ifelse(obs$index$age == 2, "age2", "age3plus")),
    drop = TRUE, lex.order = TRUE
  )
  obs$catch$sd_block <- factor(ifelse(obs$catch$age == 1, "age1", "age2plus"))

  list(
    data = obs,
    years = years,
    ages = ages,
    N_settings = list(process = "iid", init = "exp"),
    R_settings = list(process = "iid", mu_form = ~1),
    F_settings = list(
      process = "rw", mu_form = NULL,
      age_breaks = c(1:5, 8),
      mean_ages = 3:5
    ),
    M_settings = list(process = "off", mu_form = NULL, mu_supplied = ~M_assumption),
    catch_settings = list(sd_form = ~0 + sd_block),
    index_settings = list(cor_str = c("BITS Q1" = "ar1"), q_form = ~0 + q_key, sd_form = ~0 + sd_block)
  )
}

comparison <- function(source, spec) {
  comparison_age_groups <- list(F = list(`5-7+` = 5:7))
  comparison_aggregates <- c("abundance", "ssb")
  comparison_definitions <- list(
    abundance = list(
      status = "matched",
      definition = "Sum of N at ages 1-7+ over 1985-2023, in thousand fish.",
      reason = "Both series use the same reported ages and years; uncertainty for the derived total is unavailable."
    ),
    recruitment = list(
      status = "matched",
      definition = "Age-1 recruitment in the same calendar year.",
      reason = "Age 1 is the youngest modeled age and the source report's recruitment age."
    ),
    ssb = list(
      status = "matched",
      definition = "Start-of-year SSB over ages 1-7+ using stock weights and maturity from SAM.",
      reason = "Age 0 contributes no spawning biomass because its maturity is zero. Both models apply zero mortality before spawning."
    ),
    F = list(
      status = "matched",
      definition = "Annual F at ages 1-4 and one shared F state at ages 5-7+.",
      reason = "Both models use the same F groups. ICES considers F unreliable for advice."
    ),
    M = list(
      status = "matched",
      definition = "The fixed source M-at-age vector at ages 1-7.",
      reason = "The fixed age-specific M values come from the 2026 SAM fit."
    )
  )
  list(
    comparison_age_groups = comparison_age_groups,
    comparison_aggregates = comparison_aggregates,
    comparison_definitions = comparison_definitions
  )
}
