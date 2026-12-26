translate <- function(source) {
  years <- 1980:2026
  ages <- 3:14
  obs <- .database_to_tam_obs(
    source$assessment$assessment_id,
    source$inputs,
    years = years,
    ages = ages,
    sampling_times = c("IS-SMB" = 0.20),
    assumptions = source$assumptions
  )

  list(
    data = obs,
    years = years,
    ages = ages,
    R_settings = list(process = "rw", init = "free"),
    N_settings = list(process = "iid", init = "free"),
    F_settings = list(process = "cor_rw", mean_ages = 4:9),
    M_settings = list(process = "off", mu_form = NULL, mu_supplied = ~M_assumption),
    catch_settings = list(sd_form = ~1),
    index_settings = list(q_form = ~0 + q_block, sd_form = ~1)
  )
}
