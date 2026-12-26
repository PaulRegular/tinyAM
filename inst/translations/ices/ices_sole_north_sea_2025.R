translate <- function(source) {
  years <- 1957:2024
  ages <- 1:10
  assessment_id <- source$assessment$assessment_id[[1]]
  inputs <- as.data.frame(source$inputs)

  source_catch <- inputs[
    inputs$assessment_id == assessment_id &
      inputs$type == "catch" & inputs$measure == "numbers_at_age",
    , drop = FALSE
  ]
  catch_sum <- stats::aggregate(
    value ~ year + age, source_catch, sum
  )
  catch_rows <- source_catch[match(
    paste(catch_sum$year, catch_sum$age),
    paste(source_catch$year, source_catch$age)
  ), , drop = FALSE]
  catch_rows$value <- catch_sum$value
  catch_rows$fleet <- ""
  catch_rows$source_type <- "translation_assumption"
  catch_rows$source_reference <- paste(
    unique(source_catch$source_reference), collapse = "; "
  )
  catch_rows$transformation <- paste(
    "Summed landings and discards by year and age where each source series is available.",
    "The discard series starts in 2002; earlier rows contain reported landings only."
  )
  catch_rows$notes <- "Analysis-only combined catch stream; canonical fleet-specific records are unchanged."
  inputs <- rbind(
    inputs[!(inputs$assessment_id == assessment_id &
      inputs$type == "catch" & inputs$measure == "numbers_at_age"), ],
    catch_rows
  )

  surveys <- c("BTS Q3", "COAST (SNS + DYFS)")
  inputs <- inputs[!(inputs$type == "index" &
    inputs$measure == "relative_biomass_index" & inputs$survey %in% surveys), ]
  index_rows <- inputs$type == "index" & inputs$measure == "numbers_at_age" &
    inputs$survey %in% surveys
  inputs$unit[index_rows] <- "native survey index (unit unresolved)"
  obs <- .database_to_tam_obs(
    assessment_id,
    inputs,
    years = years,
    ages = ages,
    surveys = surveys,
    sampling_times = c("BTS Q3" = 0.625, "COAST (SNS + DYFS)" = 0.625),
    assumptions = source$assumptions
  )
  obs$index$q_block <- factor(
    ifelse(obs$index$age >= 5, "5+", as.character(obs$index$age)),
    levels = c(as.character(1:4), "5+")
  )
  obs$index$q_key <- interaction(
    obs$index$survey, obs$index$q_block,
    drop = TRUE, lex.order = TRUE
  )
  obs$index$sd_block <- factor(obs$index$survey)
  obs$maturity$spawn_time <- 0

  list(
    data = obs,
    years = years,
    ages = ages,
    N_settings = list(process = "iid", init = "exp"),
    R_settings = list(process = "rw", mu_form = NULL),
    F_settings = list(process = "rw", mu_form = NULL, age_breaks = c(1:5, 11), mean_ages = 2:6),
    M_settings = list(
      process = "off", mu_form = NULL,
      mu_supplied = ~M_assumption
    ),
    catch_settings = list(sd_form = ~1),
    index_settings = list(
      q_form = ~0 + q_key,
      sd_form = ~0 + sd_block
    )
  )
}

comparison <- function(source, spec) {
  comparison_outputs <- source$outputs
  comparison_definitions <- list(
    recruitment = list(
      status = "matched",
      definition = "Official same-year N at age 1; native recruitment at age 0 is retained separately.",
      reason = "The tinyAM population starts at age 1 because catch and F are fully available from that age."
    ),
    ssb = list(
      status = "matched",
      definition = "Start-of-year mature biomass over modeled ages 1-10 using official N and the shared source weights and maturity.",
      reason = "The common-definition comparison excludes age 0; native aggregate SSB remains available for context."
    )
  )
  list(
    comparison_outputs = comparison_outputs,
    comparison_definitions = comparison_definitions
  )
}
