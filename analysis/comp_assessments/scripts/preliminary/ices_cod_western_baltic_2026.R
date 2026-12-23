## Observations ----
years <- 1985:2023
ages <- 1:7
assessment_id <- source$assessment$assessment_id[[1]]
surveys <- c("BITS Q1", "BITS Q4")

obs <- database_to_tam_obs(
  assessment_id,
  source$inputs,
  years = years,
  ages = ages,
  surveys = surveys,
  exclude_index_years = list("BITS Q1" = 1996:2000, "BITS Q4" = 1999:2000),
  assumptions = source$assumptions
)

obs$maturity$spawn_time <- 0
obs$index <- obs$index[obs$index$age <= 3, , drop = FALSE]

obs$index$q_key <- interaction(
  obs$index$survey, obs$index$age, drop = TRUE, lex.order = TRUE
)
obs$index$sd_block <- interaction(
  obs$index$survey,
  ifelse(obs$index$age == 1, "age1",
    ifelse(obs$index$age == 2, "age2", "age3plus")),
  drop = TRUE, lex.order = TRUE
)
obs$catch$sd_block <- factor(ifelse(obs$catch$age == 1, "age1", "age2plus"))

## Comparisons ----
age_plus_group <- 7L
comparison_age_groups <- list(F = list(`5-7+` = 5:7))
comparison_aggregates <- c("abundance", "ssb")
comparison_definitions <- list(
  abundance = list(
    status = "matched",
    definition = "Sum of N at ages 1-7+ over 1985-2023, in thousand fish.",
    reason = "Both series use the same reported ages and years; uncertainty for the derived total is unavailable."
  ),
  recruitment = list(
    status = "matched",
    definition = "Age-1 recruitment in the same calendar year.",
    reason = "Age 1 is the youngest modeled age and the source report's recruitment age."
  ),
  ssb = list(
    status = "matched",
    definition = "Start-of-year SSB over ages 1-7+ using stock weights and maturity from SAM.",
    reason = "Age 0 contributes no spawning biomass because its maturity is zero. Both models apply zero mortality before spawning."
  ),
  F = list(
    status = "matched",
    definition = "Annual F at ages 1-4 and one shared F state at ages 5-7+.",
    reason = "Both models use the same F groups. ICES considers F unreliable for advice."
  ),
  M = list(
    status = "matched",
    definition = "The fixed source M-at-age vector at ages 1-7.",
    reason = "The fixed age-specific M values come from the 2026 SAM fit."
  )
)

background <- c(
  "### Western Baltic cod: 2026 WGBFAS assessment",
  "",
  print_sources(source$assessment),
  "",
  "| Component | Official assessment | tinyAM representation | Reason for difference |",
  "|---|------|------|------|",
  "| Years | SAM covers catch through 2025 and estimates through 2026. | Fit 1985-2023. | Stock weights for age 7+ in 2024 and 2025 are blank in the report and zero in the fit. |",
  "| Ages | The population covers ages 0-7+, with age-1 recruitment. | Start at age 1 to match reported recruitment. | This excludes age-0 observations and the FEJUCS index. |",
  "| N | The native fit includes age 0. | IID N process, exponential initialization and IID recruitment. | The translation starts one age later. |",
  "| F and M | F is considered unreliable for advice; the report supplies an age-specific M vector. | Fit independent log-F random walks at ages 1, 2, 3, 4 and 5-7 with fixed source M. | The groups match the fitted SAM states. ICES relies on harvest rate for advice. |",
  "| Catch | SAM uses catch at ages 1-7+ in thousands of fish. | Keep the fitted inputs, including 197 thousand fish at age 2 in 2022 and missing catch at age 6 in 2023. | The printed table gives 198 thousand and zero. The translation omits the SAM likelihood weight of 0.1 from 2020 onward. |",
  "| Surveys | BITS Q1 ages 1-4+ and Q4 ages 0-4+; the report specifies a 2001 start. | Fit Q1 and Q4 ages 1-3 from 2001. Use native timing and AR(1) errors over age in Q1. | The SAM object also contains earlier observations. The pooled 4+ group cannot be split among ages 4-7, and age 0 lies outside this grid. |",
  "| Biology | SAM calculates SSB at the start of the year. | Use SAM stock weights, maturity and fixed M with zero mortality before spawning. | Age 0 has zero maturity, so omitting it leaves the SSB definition unchanged. |",
  "| Outputs | The native fit confirms that the tables labelled total mortality give F and Fbar. | Compare common-age N and F, recruitment and SSB through 2023. Count the shared older F state once per year. | The arithmetic Fbar over ages 3–5 differs from the population-weighted mean in tinyAM. |",
  "",
  "This restricted comparison uses the catch, survey observations, survey timing and biology from the 2026 SAM fit. Published tables supply the population estimates."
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
    R_settings = list(process = "iid", mu_form = ~1),
    F_settings = list(
      process = "rw", mu_form = NULL,
      age_breaks = c(1:5, 8),
      mean_ages = 3:5
    ),
    M_settings = list(process = "off", mu_form = NULL, mu_supplied = ~M_assumption),
    catch_settings = list(sd_form = ~0 + sd_block),
    index_settings = list(cor_str = c("BITS Q1" = "ar1"), q_form = ~0 + q_key, sd_form = ~0 + sd_block),
    silent = silent
  )
}
