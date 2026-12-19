## Observations ----
years <- 1982:2023
ages <- 2:20
inputs <- source$inputs
compositions <- inputs[inputs$measure == "proportion_at_age" &
  inputs$sex %in% c("female", "male") & inputs$year %in% years, ]
observations <- .translation_female_biomass_observations(
  inputs, compositions,
  weight_unit = "g",
  index_time = 0.5,
  notes = "Translation only: female component of total biomass times joint-sex age proportions divided by their sex-specific weighted mean. Both sexes enter the denominator; male observations are then omitted."
)
biology <- inputs[inputs$sex == "female" & inputs$type %in% c("weight", "maturity", "M"), ]
obs <- database_to_tam_obs(
  source$assessment$assessment_id,
  rbind(observations, biology),
  years = years,
  ages = ages,
  assumptions = source$assumptions
)
obs$maturity$spawn_time <- 4 / 12
for (name in c("temperature", "start_date", "interaction")) {
  z <- inputs[inputs$type == "covariate" & inputs$observation_id == name, ]
  obs$index[[name]] <- (z$value - mean(z$value))[match(obs$index$year, z$year)]
}
sd <- inputs[inputs$measure == "index_sd", ]
biomass <- inputs[inputs$type == "index" & inputs$measure == "total_biomass", ]
cv <- sd$value / biomass$value[match(sd$year, biomass$year)]
obs$index$log_sd <- sqrt(log1p(cv^2))[match(obs$index$year, sd$year)]

## Background and comparisons ----
obs$index$sd_multiplier <- 1
obs$catch$sel_age <- pmin(obs$catch$age, 17)
age_plus_group <- 20
comparison_outputs <- source$outputs[source$outputs$sex == "female", ]
ssb_age <- comparison_outputs[comparison_outputs$measure == "numbers_at_age", ]
w <- inputs[inputs$type == "weight" & inputs$sex == "female" & is.na(inputs$survey), ]
mat <- inputs[inputs$type == "maturity", ]
f <- comparison_outputs[comparison_outputs$measure == "fishing_mortality_at_age", ]
key <- function(x) paste(x$year, x$age)
ssb_age$value <- ssb_age$value * 1e6 * w$value[match(key(ssb_age), key(w))] / 1000 *
  mat$value[match(key(ssb_age), key(mat))] * exp(-(.12 + f$value[match(key(ssb_age), key(f))]) * 4 / 12)
ssb_age$type <- "biomass"
ssb_age$measure <- "mature_biomass_at_age"
ssb_age$unit <- "t"
ssb_age$source_type <- "derived_source_output"
ssb_age$notes <- "Female May 1 mature biomass from native sex-specific N/F, original weights and maturity, fixed female M. Billion fish times grams times 1000 gives tonnes. No uncertainty reconstructed."
comparison_outputs <- rbind(comparison_outputs, ssb_age)
comparison_definitions <- list(
  N = list(status = "matched", definition = "Female begin-year abundance at age", reason = "Male states remain canonical but are not represented in this translation."),
  abundance = list(status = "matched", definition = "Total female abundance at modeled ages", reason = "Not combined-sex stock abundance."),
  recruitment = list(status = "matched", definition = "Female age-2 entry in the same calendar year", reason = "Native recruitment is combined-sex age 1; comparison uses official female N at age 2."),
  ssb = list(status = "approximate", definition = "Female May 1 SSB at modeled ages", reason = "Calculated from rounded official state reports without covariance."))
background <- c(
  "### Eastern Bering Sea yellowfin sole: official 2024 Model 23.0", "", print_sources(source$assessment), "",
  "| Component | Official assessment | tinyAM representation | Reason for difference |",
  "|---|------|------|------|",
  "| Years and ages | 1954–2024, ages 1–20+, both sexes. | 1982–2023, female ages 2–20+. | Use the VAST survey period with matching age samples. The source has zero age-1 catch weights; age 1 is omitted rather than assigned invented weights. This is one stock case, not two sex cases. |",
  "| N and recruitment | Deterministic sex-specific survival, free initial ages, fitted Ricker relationship over 1978–2018 and fixed log SD 0.6. | Deterministic female survival, exponential initial abundance and IID age-2 recruitment around a constant mean with estimated SD. | Initial ages follow survivorship under first-year mortality. Juvenile survival and the age-1 Ricker relationship are omitted. |",
  "| F | Annual intensity and ascending fishery selectivity with time deviations; ages 17+ shared. | One logistic female curve with shared F from 17+ and an AR1 annual log-F level. | Annual intensity is regularized. Annual changes in the curve are omitted. |",
  "| M | Female M fixed 0.12; male M estimated. | Female M fixed 0.12. | Estimated male mortality is retained in the database but is not compared with female fixed M. |",
  "| Catch | Total biomass and joint-sex age compositions. | Female age numbers reconstructed from total biomass, joint proportions and sex-specific catch weights. | Male cells contribute to biomass conversion but are omitted from fitting. The production file repeats 2022 fishery age proportions in 2023. The model treats these as separate observations and omits the source composition likelihood and weights. |",
  "| Survey and q | VAST biomass at time 0.5; joint age proportions predicted from time-0 N. Estimated scalar log q depends on temperature, start-date and interaction. | Female age indices at time 0.5, ascending logistic q with the same three centered supplied covariates; a common fitted multiplier on annual biomass log SDs. | The multiplier allows dispersion beyond aggregate sampling error. Composition covariance, separate age timing, source q priors and male states are omitted. |",
  "| Biology and SSB | Original empirical sex-specific weights and female maturity; May 1 female SSB. | Same original female weights, maturity and timing; no extra sex multiplier. | Comparisons cover female modeled ages. Combined-sex biomass and recruitment remain native database outputs, not directly comparable female metrics. |"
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
    R_settings = list(process = "iid", mu_form = ~ 1),
    F_settings = list(
      process = "off", mu_form = ~ logistic(sel_age) + ar1(year),
      age_breaks = c(2:17, 21)
    ),
    M_settings = list(process = "off", mu_form = NULL, mu_supplied = ~ M_assumption),
    catch_settings = list(sd_form = ~ 1),
    index_settings = list(q_form = ~ temperature + start_date + interaction + logistic(age),
      sd_form = ~ 0 + sd_multiplier, sd_supplied = ~ log_sd),
    silent = silent
  )
}
