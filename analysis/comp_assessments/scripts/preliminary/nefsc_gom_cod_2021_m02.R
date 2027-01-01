## Observations ----
assessment_id <- source$assessment$assessment_id[[1L]]
years <- 1982:2019
ages <- 1:9

obs <- database_to_tam_obs(
  assessment_id,
  source$inputs,
  years = years,
  ages = ages,
  sampling_times = c("NEFSC spring" = 0.25, "NEFSC fall" = 0.75),
  assumptions = source$assumptions
)
obs$maturity$spawn_time <- 0
obs$index$q_key <- interaction(obs$index$survey, obs$index$age, drop = TRUE)
obs$catch$relative_sd <- sqrt(log1p(0.05^2))
obs$catch$sd_multiplier <- 1
obs$catch$F_period <- cut(obs$catch$year, c(1981, 1988, 2004, 2019))

## Background and comparisons ----
age_plus_group <- 9
comparison_outputs <- source$outputs[
  source$outputs$measure %in% c("SSB", "recruitment", "numbers_at_age",
                                "total_numbers", "total_biomass"), , drop = FALSE
]
comparison_age_groups <- list(N = list(`4+` = 4:9))
comparison_aggregates <- c("ssb", "abundance", "biomass")
comparison_definitions <- list(
  ssb = list(
    status = "approximate",
    definition = "Reported annual SSB using January 1 stock weights and the digitized female maturity curve.",
    reason = "The source does not publish the numeric M02 maturity vector or an explicit spawning-time fraction. tinyAM uses the source January 1 weight convention and sets spawning time to 0; its population estimates also come from a different likelihood and model."
  ),
  recruitment = list(
    status = "matched",
    definition = "Annual age-1 recruitment in thousand fish.",
    reason = "Both assessments report age-1 recruitment in the same calendar year; tinyAM uses a different process likelihood."
  ),
  F_bar = list(
    status = "non_equivalent",
    definition = "The source reports fully selected F, while tinyAM summarizes age-specific F over selected ages.",
    reason = "The source report does not identify the fully selected age range and no numeric official F-at-age surface was recovered."
  ),
  abundance = list(
    status = "matched",
    definition = "Total beginning-of-year numbers across ages 1 to 9+.",
    reason = "Ages 4 to 9+ form one group in the reference. Rounded group totals can differ slightly from the plotted stack height."
  ),
  biomass = list(
    use_reported = TRUE,
    status = "approximate",
    definition = "Total biomass at ages 1 to 9+.",
    reason = "The M02 total biomass plot does not specify within-year timing. The translation uses January weights."
  )
)

background <- c(
  "### Gulf of Maine Atlantic cod: official 2021 M02 management-track model",
  "",
  print_sources(source$assessment),
  "",
  "| Component | Official assessment | tinyAM representation | Main difference |",
  "|---|---|---|---|",
  "| Years and ages | 1982–2019, ages 1–9+, with recruitment at age 1. | Fit 1982–2019, ages 1–9, with age 9 as the plus group. | The reported model grid is retained. |",
  "| N and recruitment | ASAP age-structured model with annual age-1 recruitment deviations. | Deterministic cohort survival with IID recruitment around a constant mean and estimated initial abundance at each older age. | tinyAM does not reproduce the source initial-state integration or recruitment likelihood. |",
  "| F and M | One fishery, three selectivity periods, fixed M of 0.2. | A shared annual log-F random walk with a logistic age curve for each source period. Supply fixed M. | Annual intensity is regularized and the source catch likelihood is simplified. |",
  "| Catch | Total fishery catch-at-age after gear-specific commercial discard mortality and 15% recreational release mortality; source CV 0.05. | Apply a common estimated multiplier to the log SD derived from the total catch CV, allowing extra age-composition error. | tinyAM uses one lognormal age-specific likelihood, not the source's full likelihood structure. |",
  "| Surveys and q | NEFSC spring and fall, plus MADMF spring; survey catchability is time-constant. The source also applies survey-specific CV reweighting. | Use NEFSC spring and fall abundance-at-age with survey-specific age-logistic q and estimated survey-level observation SD. | Published abundance-at-age estimates stand in for the source's index and composition likelihoods. MADMF age values and annual survey errors were not recovered. Sampling times 0.25 and 0.75 are seasonal approximations. |",
  "| Biology and SSB | Female time-series-average maturity and January 1 / stock weights; exact numeric M02 maturity values are not published. | Use weights from Table 8.3 and a rounded digitization of the female maturity curve; set spawn time to 0. | The digitized maturity values and January 1 timing choice are approximate. |",
  "| Outputs | Table 1 gives SSB, age-1 recruitment and fully selected F for 2012–2019. The M02 supplement plots historical estimates. | Compare SSB, recruitment, abundance and biomass over 1982–2019. Compare numbers at ages 1, 2 and 3 and sum tinyAM ages 4–9+ for the older group. | Figures 3.1–3.3 and 5.23 supply graph readings. One pixel in the stacked bars represents about 86,000 fish. Older ages cannot be separated reliably. Fully selected F does not identify age-specific rates or their abundance-weighted mean. |",
  "",
  "The 2021 combined Gulf of Maine unit is historical. The 2023 research track replaced it with four stock units; none of the old-unit inputs or outputs are assigned to those successors."
)

## Model ----
fit <- NULL
if (do_fit) {
  fit_stage <- "fit"
  fit_started <- Sys.time()
  fit <- tinyAM::fit_tam(
    data = obs, years = years, ages = ages,
    N_settings = list(process = "off", init = "free"),
    R_settings = list(process = "iid", mu_form = ~ 1),
    F_settings = list(
      process = "off", mu_form = ~ rw(year) + logistic(age, by = F_period)
    ),
    M_settings = list(process = "off", mu_form = NULL, mu_supplied = ~ M_assumption),
    catch_settings = list(sd_form = ~ 0 + sd_multiplier, sd_supplied = ~ relative_sd),
    index_settings = list(
      q_form = ~ 0 + survey + logistic(age, by = survey),
      sd_form = ~ 0 + survey
    ),
    silent = silent
  )
}
