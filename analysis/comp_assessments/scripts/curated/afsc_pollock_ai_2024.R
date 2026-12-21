## Observations ----
years <- 1978:2018
ages <- 1:15
obs <- database_to_tam_obs(source$assessment$assessment_id, source$inputs,
  years = years, ages = ages, maturity_multiplier = .5,
  weight_survey = "AI_bottom_trawl", sampling_times = c(AI_bottom_trawl = .5),
  assumptions = source$assumptions)
obs$maturity$spawn_time <- 2 / 12
obs$catch$sel_age <- pmin(obs$catch$age, 8)

## Background and comparisons ----
obs$pop_covariates$M_prior_group <- 1L
age_plus_group <- 15
comparison_aggregates <- "ssb"
comparison_definitions <- list(ssb = list(status = "approximate",
  definition = "Native female spawning biomass versus tinyAM female biomass using annual survey weights",
  reason = "The separate official constant population-weight vector is unavailable; source SSB is retained, not reconstructed under invented biology."))
background <- c(
  "### Aleutian Islands pollock: official 2024 Model 15.1", "", print_sources(source$assessment), "",
  "| Component | Official assessment | tinyAM representation | Reason for difference |",
  "|---|------|------|------|",
  "| Years and ages | 1978–2024, ages 1–15+. | 1978–2018, same ages. | Last matching fishery/survey age compositions are from 2018. Later aggregate-only observations cannot enter the age-index approximation without invented compositions. Official historical estimates also use those later data. |",
  "| N and recruitment | Deterministic survival; equilibrium initialization; Beverton–Holt recruitment with fixed steepness 0.7 and source variability setting 0.6. | Deterministic survival, exponential initial abundance and IID log recruitment with SD 0.6. | The initial profile approximates equilibrium. Recruitment has a constant median and uses the published variability setting as a log SD. The stock-recruit curve and bias correction are omitted. |",
  "| F | Annual intensity and penalized age selectivity, changing in four periods; ages 8+ share selectivity. | A logistic selectivity curve with a plateau at age 8 and AR(1) variation in annual intensity. | One selectivity curve applies throughout. The temporal blocks and smoothing penalties are omitted. |",
  "| M | One estimated constant under a prior with mean 0.2 and CV 0.2. | One shared log-M deviation with a lognormal prior matching the source mean and CV. | Prior moments are converted to a log scale. The source estimate is excluded. |",
  "| Catch | Best-estimate total biomass and separate multinomial number compositions. | Numbers reconstructed from the same totals, proportions and annual catch weights, with estimated lognormal SD. | Source likelihood, ageing error and composition weights are not reproduced. |",
  "| Index and q | NRA survey biomass plus design-based age proportions; scalar q fixed at one under ages 5–12 normalization; penalized age selectivity. | Reconstructed age indices using original survey weights; q estimated at ages 1–4 and fixed at one for ages 5+; estimated common log SD; time 0.5. | Exact configured timing is unresolved; 0.5 is a summer approximation. Fully selected ages approximate the fixed-q normalization. The total-index CVs and separate composition likelihood are omitted. |",
  "| Weights | Separate constant population weights and annual fishery/survey weights. | Original annual survey weights serve as population weights; catch conversion retains original fishery weights. | The current constant population vector was not recovered. No earlier assessment vector is silently substituted. |",
  "| Maturity and SSB | Adopted GOA female maturity, combined-sex fraction 0.5 and March spawning. | Same maturity and fraction; spawning time 2/12. | Native SSB is compared approximately because population weights differ. Shared-biology total biomass is labelled separately. |",
  "",
  "Official N is rounded to one million fish; native recruitment has finer precision and its own SE. Historical F-at-age is unavailable. The reported arithmetic mean F is not tinyAM’s population-weighted Fbar, and the terminal selectivity curve is not copied backwards.",
  "No observations are adjusted using fitted outputs."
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
    N_settings = list(process = "off", init = "exp"),
    R_settings = list(process = "iid", mu_form = ~ 1, sd = 0.6),
    F_settings = list(process = "off", mu_form = ~ logistic(sel_age) + ar1(year), age_breaks = c(1:8, 16)),
    M_settings = list(
      process = "off", mu_supplied = ~ I(0.2 / sqrt(1 + 0.2^2)),
      mu_form = ~ 0 + iid(M_prior_group, sd = sqrt(log1p(0.2^2)))
    ),
    catch_settings = list(sd_form = ~ 1),
    index_settings = list(q_form = ~ 0 + I(as.numeric(age == 1)) + I(as.numeric(age == 2)) +
      I(as.numeric(age == 3)) + I(as.numeric(age == 4)), sd_form = ~ 1),
    silent = silent
  )
}
