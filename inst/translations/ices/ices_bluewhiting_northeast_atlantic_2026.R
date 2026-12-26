# Northeast Atlantic blue whiting, ICES 2026. Retain the curated SAM grouping.
translate <- function(source) {
  years <- 1981:2026
  ages <- 1:10
  obs <- .database_to_tam_obs(
    source$assessment$assessment_id, source$inputs,
    years = years, ages = ages, assumptions = source$assumptions
  )

  # The catch and IBWSS survey have different observation error groups.
  obs$catch$sd_group <- cut_ages(obs$catch$age, c(1, 2, 3, 9, 10))
  levels(obs$catch$sd_group) <- c("1", "2", "3-8", "9-10", "9-10")
  q_group <- as.character(cut_ages(obs$index$age, c(1:5, 8)))
  obs$index$sd_group <- cut_ages(obs$index$age, c(1:4, 7, 8))
  levels(obs$index$sd_group) <- c("1", "2", "3", "4-6", "7-8", "7-8")
  obs$index$q_key <- interaction(obs$index$survey, q_group, drop = TRUE, sep = ".")

  list(
    data = obs, years = years, ages = ages,
    N_settings = list(process = "iid", init = "latent"),
    R_settings = list(process = "rw", init = "latent"),
    F_settings = list(
      process = "cor_rw", mu_form = NULL, age_breaks = c(1:9, 11), mean_ages = 3:7
    ),
    M_settings = list(process = "off", mu_form = NULL, mu_supplied = ~ M_assumption),
    catch_settings = list(sd_form = ~ 0 + sd_group, cor_str = "ar1"),
    index_settings = list(cor_str = "ar1", q_form = ~ 0 + q_key, sd_form = ~ 0 + sd_group)
  )
}

# The assessment uses millions of fish for IBWSS and thousands for population
# numbers. Only the comparison copy of catchability needs a change of scale.
comparison <- function(source, spec) {
  outputs <- source$outputs
  rows <- outputs$type %in% "catchability" & outputs$measure %in% "q" &
    outputs$survey %in% "IBWSS" & outputs$unit %in% "index per abundance unit"
  if (!any(rows)) return(list(comparison_outputs = outputs))

  survey <- source$inputs$survey %in% "IBWSS" & source$inputs$type %in% "index"
  abundance <- outputs$measure %in% "numbers_at_age"
  if (!identical(unique(source$inputs$unit[survey]), "million fish") ||
      !identical(unique(outputs$unit[abundance]), "thousand fish")) {
    cli::cli_abort("Check the IBWSS survey and population units before converting catchability.")
  }
  for (field in intersect(c("value", "se", "lwr", "upr"), names(outputs))) {
    outputs[[field]][rows] <- 1000 * outputs[[field]][rows]
  }
  outputs$unit[rows] <- "unitless"
  outputs$notes[rows] <- paste(outputs$notes[rows],
    "Converted q by 1000 for comparison with tinyAM's thousand-fish abundance scale.")
  list(comparison_outputs = outputs)
}
