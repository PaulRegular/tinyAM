## Observations ----
assessment_id <- source$assessment$assessment_id[[1]]
years <- 1970:2024
ages <- 1:10
surveys <- c(
  "Shelikof winter acoustic",
  "NMFS bottom trawl",
  "ADF&G crab/groundfish trawl",
  "Summer acoustic"
)

catch_numbers <- source$inputs[
  source$inputs$type == "catch" & source$inputs$measure == "numbers_at_age", ,
  drop = FALSE
]
if (!nrow(catch_numbers) || !setequal(catch_numbers$age, 1:15)) {
  cli::cli_abort("GOA pollock needs the published catch numbers for ages 1-15.")
}
translation_inputs <- source$inputs[
  !(source$inputs$type == "catch" & source$inputs$measure == "proportion_at_age"), ,
  drop = FALSE
]

obs <- database_to_tam_obs(
  assessment_id,
  translation_inputs,
  years = years,
  ages = ages,
  weight_survey = "",
  index_weight_source = "source",
  maturity_multiplier = 0.5,
  surveys = surveys,
  assumptions = source$assumptions
)

shelikof <- obs$index$survey == "Shelikof winter acoustic"
obs$index <- obs$index[!(shelikof & obs$index$age == 3), , drop = FALSE]

environmental <- source$inputs[
  source$inputs$type == "covariate" &
    source$inputs$measure == "environmental_covariate", ,
  drop = FALSE
]
environmental_years <- as.integer(environmental$year)
environmental_values <- as.numeric(environmental$value)
obs$pop_covariates$environmental_effect <- environmental_values[
  match(obs$pop_covariates$year, environmental_years)
]
# Model 23d fixes the measurement SD on the native environmental scale.
obs$pop_covariates$environmental_effect_sd <- ifelse(
  is.na(obs$pop_covariates$environmental_effect), NA_real_, 0.02
)

# Gate the ADF&G random walk while retaining its full set of model years.
adfg <- "ADF&G crab/groundfish trawl"
obs$index$adfg_indicator <- as.numeric(obs$index$survey == adfg)

# Reverse the age coordinate for the two acoustic surveys, producing descending
# logistic age responses; the trawl surveys retain rising logistic responses.
# Both acoustic surveys share one curve, both trawl surveys share another;
# ~0 + survey below estimates separate survey-specific q baselines.
descending_surveys <- c("Shelikof winter acoustic", "Summer acoustic")
obs$index$sel_age <- ifelse(
  obs$index$survey %in% descending_surveys,
  min(ages) + max(ages) - obs$index$age,
  obs$index$age
)
obs$index$survey_type <- ifelse(
  obs$index$survey %in% descending_surveys,
  "acoustic", "trawl"
)

catch_weights <- source$inputs[source$inputs$type == "catch_weight" &
  source$inputs$measure == "weight_at_age", ]
catch_totals <- source$inputs[source$inputs$type == "catch" &
  source$inputs$measure == "total_biomass", ]
catch_reporting <- list(
  weights = data.frame(
    year = catch_weights$year, age = catch_weights$age,
    weight = mapply(
      .translation_weight_to_kg,
      catch_weights$value, catch_weights$unit
    )
  ),
  totals = data.frame(
    year = catch_totals$year,
    yield = mapply(
      .translation_biomass_to_kg,
      catch_totals$value, catch_totals$unit
    )
  )
)

background <- c(
  "### Gulf of Alaska pollock: official 2024 Model 23d",
  "",
  print_sources(source$assessment),
  "",
  "| Component | Official assessment | tinyAM candidate | Remaining difference |",
  "|---|---|---|---|",
  "| Years and ages | Western/Central/West Yakutat, 1970-2024; ages 1-10+, recruitment at age 1. | Same years, ages, and age-10 plus group. | Model period and age range align. |",
  "| Recruitment and N | Recruitment deviations around a common mean with fixed log-SD 1.3; deterministic older-age survival; initial ages linked to recruitment and M. | IID recruitment about a constant log mean with SD fixed at 1.3; N process off and exponential initialization. | Recruitment variance and temporal structure are closer; first-year recruitment and exact initial-age construction still differ. |",
  "| F | Annual fishing intensity times double-logistic fishery selectivity, with penalized changes to ascending-limb parameters. | Rising logistic mean log-F-at-age with age/year AR1 deviations; reported mean F ages 3-10. | Static single-logistic mean plus AR1 residuals differs from time-varying double-logistic selectivity. |",
  "| M | Fixed externally supplied age-specific M, scalar fixed at 1. | Same supplied M vector; M process off. | Mortality values retained. |",
  "| Catch | Total catch biomass plus age compositions using Dirichlet-multinomial likelihood; young and terminal ages accumulated. | Published catch numbers at ages 1-15 summed to modeled 10+, fitted with a common lognormal catch-at-age SD. | Observation decomposition, aggregation and likelihood differ; published zeros are missing in tinyAM. |",
  "| Survey selectivity | Shelikof descending logistic with ages 1-2 excluded; NMFS bottom trawl and summer acoustic double logistic; ADF&G rising logistic. | Two shared logistic age responses on logit-q: descending for Shelikof/summer through reversed age, ascending for the two trawl surveys; a distinct q baseline for each survey. | Curves are shared by survey type, and single logistics approximate the source double-logistic responses. |",
  "| Survey q over time | Shelikof q linked to an environmental AR1 with measurement SD 0.02. ADF&G annual log-q RW and a bottom-trawl q prior. | A latent AR1 estimated from the 40 environmental measurements enters Shelikof logit-q. ADF&G has its own RW. | The q link, common ADF&G increment SD and absence of the bottom-trawl prior differ. |",
  "| Index observations | Separate survey biomass indices and age compositions with survey timing, age-reading error and source-specific likelihoods and weights. | Age-specific indices reconstructed from biomass/composition and survey weights, retaining source timing; supplied log-SDs plus one estimated scale per survey. | Independent lognormal age-specific observations replace native biomass/composition likelihoods; aggregate-only and pooled Shelikof age-1-3 rows omitted. |",
  "| Weights, maturity and SSB | Annual spawning weights, survival to year fraction 0.21, and female fraction 0.5. | Stock weights, survey-specific weights for index reconstruction, maturity multiplied by 0.5; beginning-year tinyAM SSB. | Source spawning weights and survival-to-spawning adjustment are not reproduced in this candidate. |",
  "",
  "The 1970-2024 translation retains supplied age-specific natural mortality, deterministic older-age survival, IID recruitment (fixed log-SD 1.3), and AR1 fishing mortality around a logistic age pattern. The surveys share age curves by type. Only ADF&G q receives a random walk. The environmental slope applies only to Shelikof q.",
  "",
  "Because q_link = 'logit', the age curves and temporal effects enter the logit-q predictor, unlike the official log-q parameterization. The older paired-age q blocks and separate ADF&G annual factor effects are no longer used in the fit. Weak q identification and sensitivity to the link should be checked after refitting.",
  "",
  "The translation uses thousand fish, average weights in kg, and biomass in tonnes. The yield panel uses original catch totals and multiplies predicted numbers by catch weights. The published 1975-2023 catch table is rounded to 0.01 million fish. Printed zeros are missing under the lognormal likelihood and predictions are conditional medians. Direct official F-at-age is unavailable. The partial reference series is reconstructed from rounded official numbers-at-age and has no reported uncertainty.",
  "",
  "The official assessment uses spawning-time biomass at fraction 0.21 with spawning weights. This translation reports beginning-year SSB using stock weights. Both the previous observed-predictor fit and the latent environmental model passed numerical checks on the November 16, 2026 SAIO release. Estimating the environmental trajectory changed terminal SSB by less than 0.01%."
)

## Background and comparisons ----
age_plus_group <- 10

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
    R_settings = list(process = "iid", mu_form = ~ 1, sd = 1.3),
    F_settings = list(process = "cor_ar1", mu_form = ~ logistic(age), mean_ages = 3:10),
    M_settings = list(process = "off", mu_form = NULL, mu_supplied = ~ M_assumption, mean_ages = 3:10),
    catch_settings = list(sd_form = ~ 1),
    covariate_settings = list(environmental_effect = list(process = "ar1", mean = 0)),
    index_settings = list(
      q_form = ~ 0 + survey + logistic(sel_age, by = survey_type) +
        for_survey("Shelikof winter acoustic", ~ 0 + environmental_effect) +
        rw(year, by = adfg_indicator),
      q_link = "logit",
      sd_form = ~ 0 + survey,
      sd_supplied = ~ relative_sd
    ),
    silent = silent
  )
}
