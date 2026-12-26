translate <- function(source) {
  years <- 1980:2023
  ages <- 0:6
  assessment_id <- source$assessment$assessment_id[[1]]
  surveys <- c("NIGFS-Q1", "NIGFS-Q4", "NIMIK")

  obs <- .database_to_tam_obs(
    assessment_id,
    source$inputs,
    years = years,
    ages = ages,
    surveys = surveys,
    sampling_times = c("NIGFS-Q1" = 0.23, "NIGFS-Q4" = 0.855, "NIMIK" = 0.48),
    assumptions = source$assumptions
  )

  obs$index$q_age <- ifelse(
    obs$index$survey == "NIGFS-Q1",
    ifelse(obs$index$age == 1, "age1", ifelse(obs$index$age <= 5, "ages2_5", "age6")),
    ifelse(
      obs$index$survey == "NIGFS-Q4",
      ifelse(obs$index$age == 0, "age0", ifelse(obs$index$age <= 3, "ages1_3", paste0("age", obs$index$age))),
      "age0"
    )
  )
  obs$index$q_key <- interaction(obs$index$survey, obs$index$q_age,
    drop = TRUE, lex.order = TRUE
  )
  obs$index$relative_sd <- 1
  has_weight <- is.finite(obs$index$relative_precision_weight)
  obs$index$relative_sd[has_weight] <-
    1 / sqrt(obs$index$relative_precision_weight[has_weight])

  list(
    data = obs,
    years = years,
    ages = ages,
    N_settings = list(process = "iid", init = "latent"),
    R_settings = list(process = "rw", init = "latent"),
    F_settings = list(process = "cor_rw", mean_ages = 1:3),
    M_settings = list(
      process = "off", mu_form = NULL,
      mu_supplied = ~M_assumption
    ),
    catch_settings = list(sd_form = ~1),
    index_settings = list(
      q_form = ~0 + q_key,
      sd_form = ~0 + survey,
      sd_supplied = ~relative_sd,
      cor_str = c("NIGFS-Q1" = "ar1", "NIGFS-Q4" = "ar1")
    )
  )
}

comparison <- function(source, spec) {
  comparison_outputs <- source$outputs
  comparison_aggregates <- c("abundance", "biomass", "ssb")
  list(
    comparison_outputs = comparison_outputs,
    comparison_aggregates = comparison_aggregates
  )
}
