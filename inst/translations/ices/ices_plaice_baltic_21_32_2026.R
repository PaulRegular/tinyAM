translate <- function(source) {
  years <- 2002:2025
  ages <- 1:7
  surveys <- c("Q1IBTS+BITS1-7+", "Q4IBTS+BITS1-7+")

  obs <- .database_to_tam_obs(
    source$assessment$assessment_id,
    source$inputs,
    years = years,
    ages = ages,
    surveys = surveys,
    assumptions = source$assumptions
  )

  q1 <- surveys[[1L]]
  obs$index$q_block <- ifelse(
    obs$index$survey == q1,
    ifelse(obs$index$age <= 2, as.character(obs$index$age),
      ifelse(obs$index$age <= 5, "3-5", ifelse(obs$index$age == 6, "6", "7+"))
    ),
    ifelse(obs$index$age <= 3, as.character(obs$index$age), "4+")
  )
  obs$index$q_key <- interaction(
    obs$index$survey, obs$index$q_block,
    drop = TRUE, lex.order = TRUE
  )
  obs$index$sd_block <- ifelse(
    obs$index$survey == q1,
    "Q1_all_ages",
    ifelse(obs$index$age == 1, "Q4_age1",
      ifelse(obs$index$age <= 5, "Q4_ages2_5", "Q4_ages6_7")
    )
  )
  obs$index$sd_block <- factor(obs$index$sd_block)
  obs$index$relative_sd <- 1 / sqrt(obs$index$relative_precision_weight)
  obs$catch$sd_block <- factor(ifelse(obs$catch$age == 1, "catch_age1", "catch_ages2_7"))

  N_settings <- list(process = "iid", init = "latent")
  R_settings <- list(process = "rw", init = "latent")
  F_settings <- list(process = "cor_rw", mu_form = NULL, age_breaks = c(1:6, 8), mean_ages = 3:5)
  M_settings <- list(
    process = "off", mu_form = NULL,
    mu_supplied = ~M_assumption
  )
  catch_settings <- list(sd_form = ~0 + sd_block)
  index_settings <- list(q_form = ~0 + q_key, sd_form = ~0 + sd_block, sd_supplied = ~relative_sd)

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
  comparison_aggregates <- c("ssb", "abundance", "recruitment")
  comparison_definitions <- list(
    recruitment = list(
      status = "matched",
      definition = "Age-1 recruitment in thousand fish.",
      reason = "Both series use age 1 on the same model-year scale."
    ),
    ssb = list(
      status = "approximate",
      definition = "Published median SSB and tinyAM spawning biomass for ages 1-7+.",
      reason = "SAM estimates an annual stock-weight process; tinyAM treats source weights as fixed."
    ),
    abundance = list(
      status = "matched",
      definition = "Sum of N-at-age over ages 1-7+ in thousand fish.",
      reason = "Official total abundance is derived from the published age-specific estimates."
    ),
    F = list(
      status = "approximate",
      definition = "Fishing mortality at ages 1-7+.",
      reason = "Both models use a shared state at ages 6-7 and correlate changes in log F across ages. Comparison still depends on the translated observation model."
    ),
    F_bar = list(
      status = "approximate",
      definition = "Official Fbar over ages 3-5.",
      reason = "The report uses an unweighted age average; tinyAM reports an abundance-weighted mean over the selected ages."
    ),
    M = list(
      status = "non_equivalent",
      definition = "Fixed age- and year-varying M input.",
      reason = "This is an input-consistency check, not an estimated-M comparison."
    ),
    biomass = list(
      status = "approximate",
      definition = "Total biomass over ages 1-7+.",
      reason = "SAM estimates a stock-weight process while tinyAM uses the supplied annual weights as fixed values."
    )
  )
  list(
    comparison_aggregates = comparison_aggregates,
    comparison_definitions = comparison_definitions
  )
}
