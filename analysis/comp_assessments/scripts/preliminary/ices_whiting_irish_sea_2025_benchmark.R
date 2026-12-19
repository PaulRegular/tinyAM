## Observations ----
years <- 1980:2023
ages <- 0:6
assessment_id <- source$assessment$assessment_id[[1]]
surveys <- c("NIGFS-Q1", "NIGFS-Q4", "NIMIK")

obs <- database_to_tam_obs(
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

## Background and comparisons ----
age_plus_group <- 6L
comparison_outputs <- source$outputs
comparison_aggregates <- c("abundance", "biomass", "ssb")

background <- c(
  "### Irish Sea whiting: 2025 ICES SAM benchmark",
  "",
  print_sources(source$assessment),
  "",
  "| Component | Official assessment | tinyAM representation | Main difference |",
  "|---|---|---|---|",
  "| Years and ages | SAM fits 1980–2023 at ages 0–6+, with age 6 as the plus group for catch and two NIGFS indices. | Fit the same years and ages with age 6 as the comparison plus group. | The age-0-only NIMIK series is retained as observed. |",
  "| Recruitment and N | Recruitment is at age 0; SAM separates age-0 process variance from the shared ages 1–6 variance. | Use a random-walk recruitment process and an IID N process with integrated initial states. | First-year states have no separate initial density. |",
  "| F and M | SAM estimates age-specific F with AR(1) correlation across ages and reports Fbar for ages 1–3; M is fixed at ages 0–6. | Use correlated random walks across F ages and retain the source M surface. | tinyAM does not reproduce the full SAM correlation and variance structure. |",
  "| Catch | Total commercial catch-at-age is fitted with one shared lognormal SD. | Keep catch-at-age and use one shared catch SD. | No extra catch-age SD groups are introduced. |",
  "| Surveys and q | NIGFS-Q1, NIGFS-Q4 and NIMIK are fitted at timing 0.23, 0.855 and 0.48; q is shared by source age groups. NIGFS residuals are AR-correlated across ages. | Keep all three surveys, timing, q groups and NIGFS relative precision weights. | Estimate an AR(1) age correlation in each NIGFS survey. NIMIK remains independent and retains its two missing observations. |",
  "| Biology and SSB | SAM supplies annual stock/catch/landings/discard weights, maturity, fixed M and spawning-time fractions. | Use the recorded stock weight, maturity and fixed M surfaces. | Source SSB is retained with its native confidence interval; tinyAM uses its own fitted population and shared biology. |",
  "",
  "The 2025 SAG summary series is stored separately and the comparison uses the benchmark reference."
)

## Model ----
fit <- NULL
if (do_fit) {
  fit_stage <- "fit"
  fit_started <- Sys.time()
  # Earlier fits from default and source-based starts both failed convergence checks.
  fit <- tinyAM::fit_tam(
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
    ),
    silent = silent
  )
}
