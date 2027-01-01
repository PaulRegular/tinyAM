translate <- function(source) {
  years <- 1957:2019
  ages <- 1:9
  assessment_id <- source$assessment$assessment_id[[1L]]
  inputs <- source$inputs

  catch_rows <- inputs$type == "catch" & inputs$measure == "numbers_at_age"
  unresolved_indices <- inputs$type == "index" & inputs$measure == "numbers_at_age"
  inputs$unit[unresolved_indices] <- "native survey index"
  surveys <- c("MS_HERAS", "IBTS_Q1", "IBTS_Q4")

  # Translate each reported catch fleet on the same stock and survey grid.
  fleets <- c("Catch 6aN", "Catch 6aS/7bc")
  by_area <- lapply(fleets, function(area) {
    rows <- !catch_rows | inputs$fleet %in% area
    data <- .database_to_tam_obs(
      assessment_id, inputs[rows, , drop = FALSE], years = years, ages = ages,
      surveys = surveys, assumptions = source$assumptions
    )
    data$catch$fleet <- area
    data
  })
  obs <- by_area[[1]]
  obs$catch <- rbind(obs$catch, by_area[[2]]$catch)
  south <- attr(by_area[[2]], "translation")$source_provenance
  attr(obs, "translation")$source_provenance <- rbind(
    attr(obs, "translation")$source_provenance,
    south[south$component == "catch", , drop = FALSE]
  )
  obs$maturity$spawn_time <- 0.67

  # HAWG 2020, Table 4.6.10. Use the published keys for ages 1-9 by area.
  obs$catch$f_sd_group <- with(obs$catch, factor(ifelse(fleet == "Catch 6aN",
    c(4, rep(5, 8))[age], c(0, 1, rep(2, 5), 3, 3)[age]
  )))
  obs$catch$sd_group <- with(obs$catch, factor(ifelse(fleet == "Catch 6aN",
    c(4, 5, rep(6, 5), 7, 7)[age], c(0, 1, rep(2, 4), 3, 3, 3)[age]
  )))

  q_age <- ifelse(obs$index$age >= 8, "8plus", paste0("age", obs$index$age))
  obs$index$q_key <- interaction(
    obs$index$survey, q_age, drop = TRUE, lex.order = TRUE
  )

  sd_age <- ifelse(
    obs$index$survey == "MS_HERAS",
    ifelse(obs$index$age == 1, "age1",
      ifelse(obs$index$age == 2, "age2",
        ifelse(obs$index$age <= 6, "ages3_6", "ages7_9")
      )
    ),
    ifelse(obs$index$survey == "IBTS_Q1",
      ifelse(obs$index$age == 2, "age2",
        ifelse(obs$index$age <= 5, "ages3_5",
          ifelse(obs$index$age <= 7, "ages6_7", "ages8_9")
        )
      ),
      ifelse(obs$index$age == 2, "age2",
        ifelse(obs$index$age <= 6, "ages3_6", "ages7_9")
      )
    )
  )
  obs$index$sd_block <- interaction(
    obs$index$survey, sd_age, drop = TRUE, lex.order = TRUE
  )

  list(
    data = obs, years = years, ages = ages,
    N_settings = list(process = "iid", init = "latent"),
    R_settings = list(process = "rw", init = "latent"),
    F_settings = list(process = "cor_rw", mu_form = NULL, mean_ages = 3:6,
      age_breaks = c(1:8, 10), sd_form = ~0 + f_sd_group),
    M_settings = list(process = "off", mu_form = NULL, mu_supplied = ~M_assumption),
    catch_settings = list(sd_form = ~0 + sd_group),
    index_settings = list(cor_str = "ar1", q_form = ~0 + q_key, sd_form = ~0 + sd_block)
  )
}

comparison <- function(source, spec) {
  source_F <- source$outputs[
    source$outputs$type == "mortality" &
      source$outputs$measure == "fishing_mortality_at_age",
    , drop = FALSE
  ]
  F_groups <- split(
    seq_len(nrow(source_F)),
    paste(source_F$year, source_F$age, sep = "\034")
  )
  combined_F <- do.call(rbind, lapply(F_groups, function(i) {
    rows <- source_F[i, , drop = FALSE]
    row <- rows[1L, , drop = FALSE]
    row$value <- sum(as.numeric(rows$value))
    row$region <- NA_character_
    row$fleet <- NA_character_
    row$source_type <- "derived_source_output"
    row$se <- row$lwr <- row$upr <- NA_real_
    row$notes <- paste(
      "Derived total F by summing the two source area-specific F-at-age series.",
      "The original area-specific values remain in the source outputs."
    )
    row
  }))
  comparison_outputs <- rbind(
    source$outputs[!(
      source$outputs$type == "mortality" &
        source$outputs$measure == "fishing_mortality_at_age"
    ), , drop = FALSE],
    combined_F
  )
  comparison_aggregates <- c("abundance", "biomass", "ssb", "F_bar")
  comparison_definitions <- list(
    abundance = list(
      status = "matched",
      definition = "Beginning-of-year abundance summed over ages 1-9+.",
      reason = "Derived from the full reported N-at-age series; no uncertainty is available for the sum."
    ),
    recruitment = list(
      status = "matched",
      definition = "Beginning-of-year recruitment at age 1 in thousand fish.",
      reason = "The age and source scale match. Recruitment follows a random walk in log abundance."
    ),
    N = list(
      status = "matched",
      definition = "Beginning-of-year N at ages 1-9+ in thousand fish.",
      reason = "The model age grid and reported population ages match."
    ),
    F = list(
      status = "approximate",
      definition = "Total F at age formed by summing the 6.a North and 6.a South/7.b-c components.",
      reason = "Both models estimate area-specific F states. The comparison sums them over the two catch fleets."
    ),
    F_bar = list(
      status = "approximate",
      definition = "N-weighted total F over ages 3-6 in both models.",
      reason = "Both series use total F and abundance weighting over the same ages."
    ),
    M = list(
      status = "matched",
      definition = "Fixed source M-at-age input, repeated over 1957-2019.",
      reason = "This is an input-consistency check; M is not independently estimated by either model."
    ),
    biomass = list(
      status = "matched",
      definition = "Total biomass over ages 1-9+ using source N and stock weight-at-age.",
      reason = "The comparison uses the same source weights and age range."
    ),
    ssb = list(
      status = "matched",
      definition = "Spawning biomass using source N, weight, maturity, and 0.67-year survival to spawning.",
      reason = "The source spawning fractions and biological inputs are applied to both definitions."
    )
  )
  list(
    comparison_outputs = comparison_outputs,
    comparison_aggregates = comparison_aggregates,
    comparison_definitions = comparison_definitions
  )
}
