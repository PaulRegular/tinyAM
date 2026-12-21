## Observations ----
years <- 1975:2023
ages <- 1:20
comparison_years <- 1982:2023
inputs <- source$inputs
compositions <- inputs[inputs$measure == "proportion_at_age" &
  inputs$sex %in% c("female", "male") & inputs$year %in% years &
  (inputs$type == "catch" | inputs$year %in% comparison_years), ]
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
obs$index$q_age <- pmin(obs$index$age, 17)
obs$catch$sel_age <- pmin(obs$catch$age, 17)
obs$catch$era <- cut(obs$catch$year, c(1975, 1985, 1990, 2008, 2024), right = FALSE)
obs$catch$band <- cut(obs$catch$age, c(0, 6, 16, 20))

## Background and comparisons ----
# Preserve the paired years and ages used in the paper while fitting the
# earlier sex-specific catches and modeling recruitment at age 1.
age_plus_group <- 20
comparison_outputs <- source$outputs[source$outputs$sex == "female" &
  source$outputs$year %in% comparison_years, ]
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
  N = list(status = "matched", definition = "Female begin-year abundance at age",
           reason = "Both series represent females."),
  abundance = list(status = "matched", ages = 2:20,
                   definition = "Female abundance at ages 2–20+",
                   reason = "Sum of January numbers at age over the common age range."),
  recruitment = list(status = "matched", ages = 2L,
                     definition = "Female age-2 entry in the same calendar year",
                     reason = "Both models recruit at age 1. The comparison uses female N at age 2 from each model."),
  ssb = list(status = "approximate", ages = 2:20,
             definition = "Female May 1 SSB at ages 2–20+",
             reason = "Calculated from rounded official state reports without covariance.")
)
background <- c(
  "### Eastern Bering Sea yellowfin sole: official 2024 Model 23.0", "", print_sources(source$assessment), "",
  "| Component | Official assessment | tinyAM representation | Reason for difference |",
  "|---|------|------|------|",
  "| Years and ages | 1954–2024, ages 1–20+, both sexes. | 1975–2023, female ages 1–20+. | Sex-specific catch compositions begin in 1975. The VAST survey biomass series starts in 1982. The last year with biomass and composition data for both series is 2023. |",
  "| N and recruitment | Deterministic survival by sex, free initial numbers and age-1 recruitment with a Ricker penalty in 1978–2018 (log SD 0.6). | Deterministic female survival, free initial numbers and IID log recruitment deviations at age 1 with estimated SD. | A constant mean replaces the stock–recruit relationship restricted to part of the series. |",
  "| F | Annual intensity and annual changes in logistic selectivity, with F shared at ages 17+. | Annual intensity and separate logistic curves for 1975–84, 1985–89, 1990–2007 and 2008–23. F is shared at ages 17+. | Four fishery periods approximate the annual changes in selectivity. |",
  "| M | Female M fixed at 0.12 and male M estimated. | Female M fixed at 0.12. | Only females enter the population model. |",
  "| Catch | Total biomass and joint age and sex proportions. The source repeats the 2022 proportions in 2023. | Female numbers at age with separate log SDs for ages 1–6, 7–16 and 17–20+ and AR1 errors across ages within a year. | Proportions and catch weights for both sexes convert biomass to numbers. The model fits positive female observations and treats each year separately. |",
  "| Survey and q | Midyear VAST biomass, age proportions based on January numbers, and log q effects of temperature, start date and their interaction. | Midyear female indices with the same covariates and logistic selectivity constant from age 17. Age-specific multipliers scale the annual biomass log SDs. | Reconstructed indices combine the biomass and composition observations at a common time and omit the prior on q. |",
  "| Biology and SSB | Empirical weights by sex, female maturity and May 1 spawning. | Same female weights, maturity and spawning date. | The paper compares 1982–2023 female age-2 entry, total abundance, SSB and abundance-weighted mean F over ages 2–20+. |"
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
    N_settings = list(process = "off", init = "free"),
    R_settings = list(process = "iid", mu_form = ~ 1),
    F_settings = list(
      process = "off", mu_form = ~ factor(year) + logistic(sel_age, by = era),
      age_breaks = c(1:17, 21), mean_ages = 2:20
    ),
    M_settings = list(process = "off", mu_form = NULL, mu_supplied = ~ M_assumption),
    catch_settings = list(sd_form = ~ 0 + band, cor_str = "ar1"),
    index_settings = list(q_form = ~ temperature + start_date + interaction + logistic(q_age),
      sd_form = ~ 0 + factor(age), sd_supplied = ~ log_sd),
    silent = silent
  )
}
