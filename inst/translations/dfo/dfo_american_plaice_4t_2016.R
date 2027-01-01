# American plaice in 4T, DFO 2016.
translate <- function(source) {
  years <- 1976:2015
  ages <- 4:16
  sampling_times <- c(
    "DFO Research Vessel Trawl Survey" = 8.5,
    "Mobile Gear Sentinel Survey" = 7.5
  ) * 0.083333

  obs <- .database_to_tam_obs(
    source$assessment$assessment_id,
    source$inputs,
    years = years,
    ages = ages,
    weight_survey = "",
    surveys = names(sampling_times),
    sampling_times = sampling_times,
    assumptions = source$assumptions
  )

  if (any(obs$catch$obs == 0)) {
    cli::cli_abort("Use the SAIO data with original 2016 VPA inputs. The earlier tables round seven positive catches to zero.")
  }

  obs$index$samp_time <- unname(sampling_times[as.character(obs$index$survey)])
  # The logit link caps RV q at 1. Rescale Sentinel to allow q up to exp(0.5)
  # in the original units. Multiply its estimated q by exp(0.5) for reporting.
  sentinel <- obs$index$survey == "Mobile Gear Sentinel Survey"
  obs$index$obs[sentinel] <- obs$index$obs[sentinel] / exp(0.5)
  obs$index$q_key <- interaction(
    obs$index$survey, obs$index$age,
    drop = TRUE, sep = "."
  )

  # Match the VPA's initial natural mortality means and SDs with lognormal priors.
  pop <- obs$pop_covariates
  pop$M_assumption <- ifelse(pop$age <= 9, 0.6, 0.3)
  pop$M_group <- cut_ages(pop$age, c(4, 10, 16))
  pop$initial_log_SD <- sqrt(log1p((0.05 / pop$M_assumption)^2))
  pop$M_median <- pop$M_assumption * exp(-0.5 * pop$initial_log_SD^2)
  obs$pop_covariates <- pop

  list(
    data = obs, years = years, ages = ages,
    N_settings = list(process = "off", init = "free"),
    R_settings = list(process = "rw", mu_form = NULL),
    F_settings = list(process = "cor_rw", mu_form = NULL, age_breaks = c(4:15, 17)),
    M_settings = list(
      process = "off", mu_supplied = ~ M_median,
      mu_form = ~ 0 + iid(M_group, by = initial_log_SD, sd = 1) +
        rw(year, by = M_group, sd = 0.075)
    ),
    catch_settings = list(sd_form = ~ 0, sd_supplied = ~ I(0.05)),
    index_settings = list(
      q_form = ~ 0 + q_key, q_link = "logit", sd_form = ~ 0 + q_key
    )
  )
}

comparison <- function(source, spec) {
  comparison_aggregates <- c("abundance", "ssb")
  groups <- list(`4-9` = 4:9, `10+` = 10:16)
  comparison_age_groups <- list(F = groups, M = groups)
  comparison_definitions <- list(
    abundance = list(
      status = "matched",
      definition = "Total January 1 abundance summed over ages 4-16+.",
      reason = "The reference sums January numbers at age from Table 7. A sum of point estimates can differ from a posterior median."
    ),
    recruitment = list(
      status = "matched",
      definition = "January 1 abundance at age 4 in the same calendar year.",
      reason = "DFO reports age-4 recruitment in the Figure 5 table. These medians differ from Table 7 numbers at age 4."
    ),
    F_bar = list(
      status = "approximate", weight_groups = TRUE,
      definition = "Mean F across ages 4-16+, weighted by January abundance.",
      reason = "The VPA weights F within ages 4-9 and 10+ by abundance. Combining the two published medians with Table 7 totals approximates the full posterior summary."
    ),
    ssb = list(
      status = "matched",
      definition = "Beginning-of-year spawning biomass using January 1 N, weight-at-age and maturity-at-age.",
      reason = "The reference uses reported January numbers at age and the original VPA weights and maturity used in tinyAM. The 2015 sum is 59,900 t. The reported posterior median SSB is 55,023 t."
    )
  )
  list(
    comparison_aggregates = comparison_aggregates,
    comparison_age_groups = comparison_age_groups,
    comparison_definitions = comparison_definitions
  )
}
