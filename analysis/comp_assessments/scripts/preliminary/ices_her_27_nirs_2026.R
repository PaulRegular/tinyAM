## Observations ----
years <- 1980:2025
ages <- 1:8
survey <- "Irish Sea Acoustic Survey (ISAS; AC(7.aN))"

obs <- database_to_tam_obs(
  source$assessment$assessment_id,
  source$inputs,
  years = years,
  ages = ages,
  surveys = survey,
  sampling_times = setNames(8 / 12, survey),
  assumptions = source$assumptions
)
obs$maturity$spawn_time <- 0.75
obs$catch$sd_key <- factor(obs$catch$age == 1)
obs$index$q_key <- factor(pmin(obs$index$age, 7))
obs$index$sd_key <- factor(obs$index$age == 1)

## Comparisons and background ----
age_plus_group <- 8L
comparison_aggregates <- c("ssb", "biomass")
comparison_definitions <- list(
  ssb = list(status = "approximate",
    definition = "September spawning biomass over ages 1–8+.",
    reason = "tinyAM applies 75% of both mortalities before spawning. SAM uses 90% of F and 75% of M."),
  biomass = list(status = "approximate", use_reported = TRUE,
    definition = "Reported total biomass against January N times stock weights.",
    reason = "ICES uses third-quarter stock weights. Exact biomass timing is uncertain.")
)
background <- c(
  "### Irish Sea herring, 2026",
  "",
  print_sources(source$assessment),
  "",
  "ICES HAWG section 8 and the [stock annex](https://doi.org/10.17895/ices.pub.32168451) describe calendar years, ages in winter rings and September spawning. The April–March convention belongs to Celtic Sea herring.",
  "",
  "Use the published age-specific catch without rescaling. Catch is missing in 2009. The 2021 catch numbers and weights imply 6,345 t against a reported 7,208 t. Approximate the ISAS survey date by 1 September and omit the aggregate ISSS spawning index because it lacks ages.",
  "",
  "Recruitment follows a random walk. Older cohorts share a survival SD. F increments are correlated across ages with one SD. Ages 7 and 8+ share F and catchability. Catch and index errors each use separate SDs for age 1 and older ages. The SAM prediction-dependent variance is omitted.",
  "",
  "SSB uses 75% of both F and M before spawning. SAM uses 90% of F. ICES reports Fbar as an arithmetic mean rate per year at ages 2–4. The tinyAM mean is population-weighted."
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
    N_settings = list(process = "iid", init = "exp"),
    R_settings = list(process = "rw", mu_form = NULL),
    F_settings = list(
      process = "cor_rw", mu_form = NULL,
      age_breaks = c(1:7, 9), mean_ages = 2:4
    ),
    M_settings = list(process = "off", mu_form = NULL, mu_supplied = ~M_assumption),
    catch_settings = list(sd_form = ~0 + sd_key),
    index_settings = list(cor_str = "ar1", q_form = ~0 + q_key, sd_form = ~0 + sd_key),
    silent = silent
  )
}
