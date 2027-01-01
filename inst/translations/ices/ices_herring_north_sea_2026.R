# North Sea autumn-spawning herring, ICES 2026. Ages count winter rings.
translate <- function(source) {
  years <- 1947:2025
  ages <- 0:8
  surveys <- c("HERAS", "IBTS-Q1", "IBTS0", "IBTS-Q3")

  obs <- .database_to_tam_obs(
    source$assessment$assessment_id, source$inputs,
    years = years, ages = ages,
    surveys = surveys, assumptions = source$assumptions
  )

  # Apply the assessment offset once to the SMS-2023 surface.
  obs$pop_covariates$M_assumption <- obs$pop_covariates$M_assumption + 0.02

  obs$catch$sd_block <- cut_ages(obs$catch$age, c(0, 2, 7, 8))
  levels(obs$catch$sd_block) <- c("ages_0_1", "ages_2_6", "ages_7_8", "ages_7_8")
  heras <- obs$index$survey == "HERAS"
  q3 <- obs$index$survey == "IBTS-Q3"
  heras_sd <- cut_ages(obs$index$age[heras], c(1:4, 7, 8))
  levels(heras_sd) <- c("1", "2", "3", "4_6", "7_8", "7_8")
  q3_sd <- cut_ages(obs$index$age[q3], c(0, 2, 5))
  levels(q3_sd) <- c("0_1", "2_5")
  obs$index$sd_block <- obs$index$survey
  obs$index$sd_block[heras] <- paste0("HERAS_", heras_sd)
  obs$index$sd_block[q3] <- paste0("IBTS-Q3_", q3_sd)
  obs$index$sd_block <- factor(obs$index$sd_block)
  heras_q <- cut_ages(obs$index$age[heras], c(1, 3, 8))
  levels(heras_q) <- c("1_2", "3_8")
  obs$index$q_key <- obs$index$survey
  obs$index$q_key[heras] <- paste0("HERAS_", heras_q)
  obs$index$q_key[q3] <- paste0("IBTS-Q3_", obs$index$age[q3])
  obs$index$q_key <- factor(obs$index$q_key)

  obs$catch$F_sd_group <- cut(obs$catch$age, c(0, 2, 6, 9), right = FALSE)

  list(
    data = obs, years = years, ages = ages,
    R_settings = list(process = "rw", init = "free"),
    N_settings = list(process = "iid", init = "free"),
    F_settings = list(
      process = "cor_rw", mu_form = NULL, age_breaks = c(0:7, 9),
      sd_form = ~ 0 + F_sd_group, mean_ages = 2:6
    ),
    M_settings = list(process = "off", mu_form = NULL, mu_supplied = ~ M_assumption),
    catch_settings = list(sd_form = ~ 0 + sd_block),
    index_settings = list(
      q_form = ~ 0 + q_key, sd_form = ~ 0 + sd_block,
      cor_str = c(`IBTS-Q3` = "ar1")
    )
  )
}
