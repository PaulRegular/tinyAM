# Western Baltic spring-spawning herring, ICES 2026.
translate <- function(source, plus_age = 5L) {
  years <- 1991:2025

  # Match the earliest survey plus group at age 5, or pool at 4 for sensitivity.
  if (!is.numeric(plus_age) || length(plus_age) != 1L || !plus_age %in% 4:5) {
    cli::cli_abort("Supply age 4 or 5 for {.arg plus_age}.")
  }
  ages <- 0:plus_age
  obs <- .database_to_tam_obs(
    source$assessment$assessment_id, source$inputs,
    years = years, ages = ages,
    surveys = c("HERAS", "GERAS", "N20", "IBTS/BITSQ1"),
    assumptions = source$assumptions
  )

  catch_block <- cut_ages(obs$catch$age, c(0, 1, 2, max(ages)))
  levels(catch_block) <- c("sam_sd_5", "sam_sd_6", "sam_sd_0")
  obs$catch$sd_block <- factor(as.character(catch_block))
  geras <- obs$index$survey == "GERAS"
  geras_q <- cut_ages(obs$index$age[geras], 1:3)
  levels(geras_q) <- c("sam_q_2", "sam_q_2", "sam_q_7")
  obs$index$q_key <- with(obs$index, ifelse(
    survey == "HERAS", ifelse(age == 2, "sam_q_0", "sam_q_1"),
    ifelse(survey == "N20", "sam_q_3", paste0("sam_q_", age + 1L))
  ))
  obs$index$q_key[geras] <- as.character(geras_q)
  obs$index$q_key <- factor(obs$index$q_key)
  obs$index$sd_block <- factor(ifelse(
    obs$index$survey == "HERAS", "sam_sd_1",
    ifelse(obs$index$survey == "GERAS", "sam_sd_2",
      ifelse(obs$index$survey == "N20", "sam_sd_3", "sam_sd_4")
    )
  ))
  obs$index$relative_sd[!is.finite(obs$index$relative_sd)] <- 1

  list(
    data = obs, years = years, ages = ages,
    R_settings = list(process = "rw", init = "free"),
    N_settings = list(process = "iid", init = "free"),
    F_settings = list(process = "cor_rw", mu_form = NULL, mean_ages = 2:plus_age),
    M_settings = list(process = "off", mu_form = NULL, mu_supplied = ~ M_assumption),
    catch_settings = list(sd_form = ~ 0 + sd_block),
    index_settings = list(q_form = ~ 0 + q_key, sd_form = ~ 0 + sd_block, sd_supplied = ~ relative_sd)
  )
}
