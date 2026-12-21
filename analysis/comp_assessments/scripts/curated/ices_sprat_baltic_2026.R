## Observations ----
years <- 1974:2025
ages <- 1:8
obs <- database_to_tam_obs(
  source$assessment$assessment_id,
  source$inputs,
  years = years,
  ages = ages,
  surveys = c(
    "BIAS_October_SD22_29_32_recent",
    "BIAS_October_SD22_29_early",
    "BASS_May_SD24_26_28",
    "BIAS_October_age0_shifted_to_age1"
  ),
  assumptions = source$assumptions
)

obs$index$sd_block <- factor(obs$index$survey)
obs$maturity$spawn_time <- .4
q_age <- as.character(cut_ages(obs$index$age, c(1:6, 8)))
obs$index$q_key <- interaction(obs$index$survey, q_age,
  drop = TRUE, sep = "."
)
# WGBFAS 2026 Table 7.16 assigns a distinct power to age 1 in each survey.
obs$index$q_power_group <- with(
  obs$index, ifelse(age == 1, as.character(survey), NA_character_)
)

## Background and comparisons ----
age_plus_group <- 8

background <- c(
  "### Baltic sprat: official 2026 SAM assessment", "", print_sources(source$assessment),
  "", "| Component | Official assessment | tinyAM representation | Reason for difference |", "|---|------|------|------|",
  "| Years | Catch and historical inputs cover 1974–2025. The assessment also estimates age-1 recruitment in 2026. | Fit 1974–2025. | The 2025 age-0 survey observation informs the 2026 intermediate year, outside the fitted period. |",
  "| Ages | Ages 1–8+, with age 8 as the plus group. | Ages 1–8, with age 8 as the plus group. | The reported age range is retained. |",
  "| N | Recruitment follows a random walk. Ages 2–8 share a separate process variance. | Use random-walk recruitment and independent cohort deviations. Integrate all first-year log abundances as random effects without an initial penalty. | Table 7.16 omits the initial-state setting, so we assume the SAM default. |",
  "| F | Log F follows a random walk with AR(1) correlation across ages. Ages 7 and 8+ share F. | Use seven F states with correlated annual increments and a common SD. | Both models use ages 3–5 for average F. |",
  "| M | Annual age-specific natural mortality varies with cod predation. | The reported M-at-age surface is supplied as fixed mortality. | The numerical source surface is retained; tinyAM does not reproduce how SMS generated M. |",
  "| Catch | One aggregate catch-at-age series in thousands of fish. | Fit independent lognormal errors with one catch SD. | These match the observation settings in Table 7.16. |",
  "| Index | Four acoustic series include an age-0 index shifted to age 1 the following year. Table 7.16 specifies a separate age-1 power for each series. | Estimate four powers of abundance at survey time. Within each survey, share catchability over ages 6–8 and estimate one observation SD. | The powers allow catchability at age 1 to vary with year-class strength. Survey timing is approximate. |",
  "| Weights and maturity | Catch and stock weights are equal and annual. Maturity is constant at 0.17, 0.93, then 1.0 for ages 3–8. | Use the reported weight and maturity inputs. | No biological surface is substituted. |",
  "| SSB | SAM reports SSB and Fbar estimates with lower and upper bounds. | Both models apply 40% of F and M before spawning. The common-definition comparison uses official N/F/M and the same supplied weights/maturity. | Native reported SSB and intervals remain separate from this derived comparison; no uncertainty is invented for the derived sum. |",
  "", "The fit uses tinyAM's default starting values. The 2026 intermediate-year recruitment represents the 2025 year class and is excluded from this fit and common-period comparison. Survey timing is approximated as 0.8 for October and 0.375 for May."
)

## Model ----
fit <- NULL
if (do_fit) {
  fit_stage <- "fit"
  fit_started <- Sys.time()
  fit <- tinyAM::fit_tam(
    data = obs,
    years = years,
    ages = ages,
    N_settings = list(process = "iid", init = "latent"),
    R_settings = list(process = "rw", init = "latent"),
    F_settings = list(
      process = "cor_rw", mu_form = NULL, age_breaks = c(1:7, 9), mean_ages = 3:5
    ),
    M_settings = list(process = "off", mu_form = NULL, mu_supplied = ~ M_assumption),
    catch_settings = list(sd_form = ~ 1),
    index_settings = list(
      q_form = ~ 0 + q_key + q_power(N, by = q_power_group),
      sd_form = ~ 0 + sd_block
    ),
    silent = silent
  )
}
