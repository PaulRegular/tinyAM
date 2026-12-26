translate <- function(source) {
  years <- 1985:2025
  ages <- 0:7
  assessment_id <- source$assessment$assessment_id[[1]]
  surveys <- c("BITS Q4", "BITS Q1", "FEJUCS")

  obs <- .database_to_tam_obs(
    assessment_id,
    source$inputs,
    years = years,
    ages = ages,
    surveys = surveys,
    assumptions = source$assumptions
  )

  obs$maturity$spawn_time <- 0
  obs$catch$f_age_group <- factor(ifelse(
    obs$catch$age == 0, "age0",
    ifelse(obs$catch$age == 1, "age1",
      ifelse(obs$catch$age == 2, "age2",
        ifelse(obs$catch$age <= 4, "age3_4", "age5plus")
      )
    )
  ), levels = c("age0", "age1", "age2", "age3_4", "age5plus"))
  obs$catch$sd_block <- factor(ifelse(obs$catch$age == 1, "age1", "age2plus"),
    levels = c("age1", "age2plus"))
  obs$index$q_key <- interaction(obs$index$survey, obs$index$age,
    drop = TRUE, lex.order = TRUE
  )
  obs$index$sd_block <- with(obs$index, ifelse(
    survey == "BITS Q4",
    ifelse(age == 0, "q4_age0", ifelse(age == 1, "q4_age1", "q4_age2plus")),
    ifelse(survey == "BITS Q1",
      ifelse(age == 1, "q1_age1", ifelse(age == 2, "q1_age2", "q1_age3plus")),
      "FEJUCS_age0"
    )
  ))
  obs$index$sd_block <- factor(obs$index$sd_block, levels = c(
    "q4_age0", "q4_age1", "q4_age2plus", "q1_age1", "q1_age2", "q1_age3plus", "FEJUCS_age0"
  ))

  list(
    data = obs,
    years = years,
    ages = ages,
    N_settings = list(process = "iid", init = "exp"),
    R_settings = list(process = "iid", mu_form = ~1),
    F_settings = list(
      process = "iid",
      mu_form = ~0 + f_age_group,
      mean_ages = 3:5
    ),
    M_settings = list(process = "off", mu_form = NULL, mu_supplied = ~M_assumption),
    catch_settings = list(sd_form = ~0 + sd_block),
    index_settings = list(q_form = ~0 + q_key, sd_form = ~0 + sd_block)
  )
}

comparison <- function(source, spec) {
  # Age 0 is a structural zero in SAM, not a fitted F state.
  comparison_outputs <- source$outputs[!with(source$outputs,
    measure == "fishing_mortality_at_age" & !is.na(age) & age == 0), , drop = FALSE]
  comparison_age_groups <- list(F = list(`5-7` = 5:7))
  comparison_aggregates <- c("abundance", "ssb")
  comparison_definitions <- list(
    abundance = list(
      status = "matched",
      definition = "Total N over ages 0-7+, in thousand fish.",
      reason = "The source total is derived from the same complete SAM N-at-age grid; uncertainty is unavailable for the derived total."
    ),
    ssb = list(
      status = "matched",
      definition = "Start-of-year SSB using N-at-age, stock weights and maturity at ages 0-7+.",
      reason = "The source and tinyAM use the same supplied stock weights, maturity and zero pre-spawning mortality fractions."
    ),
    recruitment = list(
      status = "approximate",
      definition = "tinyAM recruitment at age 0 compared with same-year source N-at-age 0.",
      reason = "The SAM report calls age 1 recruitment; tinyAM's recruitment is the youngest modeled age (0), so the dashboard compares same-year N at age 0 rather than shifting cohorts."
    ),
    F = list(
      status = "approximate",
      definition = "Annual F at ages 1-4 and a shared state at ages 5-7+.",
      reason = "Exclude the structural zero at age 0. Compare the shared SAM state with tinyAM rates weighted by official N at ages 5-7+. ICES considers F unreliable for advice."
    ),
    M = list(
      status = "matched",
      definition = "Fixed annual natural mortality at ages 0-7+.",
      reason = "The same fixed source M-at-age surface is supplied to tinyAM."
    )
  )
  list(
    comparison_outputs = comparison_outputs,
    comparison_age_groups = comparison_age_groups,
    comparison_aggregates = comparison_aggregates,
    comparison_definitions = comparison_definitions
  )
}
