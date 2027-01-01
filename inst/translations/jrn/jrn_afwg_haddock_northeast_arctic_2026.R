translate <- function(source) {
  years <- 1950:2026
  ages <- 3:13
  surveys <- c(
    "RU-BTr-Q4", "BS-NoRU-Q1(Aco)",
    "BS-NoRu-Q1(BTr)", "FLT007:Eco-NoRu-Q3(Btr)"
  )

  translation_inputs <- source$inputs[
    !(source$inputs$type == "index" & source$inputs$measure == "index_by_age_group"), ,
    drop = FALSE
  ]
  obs <- .database_to_tam_obs(
    source$assessment$assessment_id,
    translation_inputs,
    years = years,
    ages = ages,
    surveys = surveys,
    assumptions = source$assumptions
  )

  obs$catch$catch_sd_group <- factor(ifelse(obs$catch$age == 3, "age3", "age4plus"))
  obs$catch$F_sd_group <- factor(ifelse(
    obs$catch$age == 3, "age3", "age4plus"
  ))
  obs$index$q_age_group <- ifelse(obs$index$age == 3, "age3", ifelse(
    obs$index$survey == "RU-BTr-Q4", "age4-8",
    ifelse(obs$index$survey == "BS-NoRU-Q1(Aco)" & obs$index$age <= 7, "age4-7",
    ifelse(obs$index$survey == "BS-NoRU-Q1(Aco)", "age8-9",
    ifelse(obs$index$survey == "BS-NoRu-Q1(BTr)" & obs$index$age <= 7, "age4-7",
    ifelse(obs$index$survey == "BS-NoRu-Q1(BTr)", "age8-10", "age4-9")))))
  )
  obs$index$q_key <- interaction(
    obs$index$survey, obs$index$q_age_group,
    drop = TRUE, sep = "."
  )

  list(
    data = obs,
    years = years,
    ages = ages,
    N_settings = list(process = "iid", init = "latent"),
    R_settings = list(process = "rw", init = "latent"),
    F_settings = list(
      process = "cor_rw", mu_form = NULL,
      sd_form = ~0 + F_sd_group, age_breaks = c(3:8, 14), mean_ages = 4:7
    ),
    M_settings = list(
      process = "off", mu_form = NULL, mu_supplied = ~M_assumption
    ),
    catch_settings = list(sd_form = ~0 + catch_sd_group),
    index_settings = list(
      q_form = ~0 + q_key,
      sd_form = ~0 + survey,
      cor_str = "ar1"
    )
  )
}

comparison <- function(source, spec) {
  comparison_aggregates <- "ssb"
  comparison_definitions <- list(
    F_bar = list(
      status = "approximate",
      definition = "N-weighted mean fishing mortality at ages 4-7, recalculated from official F-at-age and N-at-age.",
      reason = "The published Fbar is for ages 4-7; the common comparison applies tinyAM's population-weighted definition."
    ),
    ssb = list(
      status = "matched",
      definition = "Beginning-of-year SSB from N-at-age, stock weight, maturity and zero pre-spawning mortality.",
      reason = "The official source surfaces and spawning fractions provide the same biological definition."
    )
  )
  list(
    comparison_aggregates = comparison_aggregates,
    comparison_definitions = comparison_definitions
  )
}
