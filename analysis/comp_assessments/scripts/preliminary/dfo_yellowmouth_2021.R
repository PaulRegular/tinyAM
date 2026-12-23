## Observations ----
years <- 1990:2019
ages <- 1:30
source_ages <- 1:60
inputs <- source$inputs
biology <- subset(source$assumptions, component == "biology")
survey_names <- c("Queen Charlotte Sound synoptic trawl survey",
                  "West Coast Haida Gwaii synoptic trawl survey")

# Appendix E.4.1 defines age class a as [a-1, a). Tables D.2 and D.4.
weight_kg <- function(age, sex) {
  parameter <- function(key) {
    b <- biology[biology$setting == key, ]
    as.numeric(b$value[match(sex, b$sex)])
  }
  length_cm <- parameter("growth_Linf_cm") *
    (1 - exp(-parameter("growth_rate_per_year") * (age - parameter("growth_t0_years"))))
  exp(parameter("length_weight_log_a")) * length_cm^parameter("length_weight_exponent_b")
}

# Keep visible bars only. Match both sexes to one midyear biomass before selecting females.
p <- subset(inputs, measure == "proportion_at_age" & year %in% years &
              (type == "catch" | survey %in% survey_names))
totals <- subset(inputs, measure == "total_biomass")
numbers <- do.call(rbind, lapply(split(p, p$observation_id), function(d) {
  stream <- if (d$type[1] == "catch") "fleet" else "survey"
  b <- totals[totals$year == d$year[1] & totals[[stream]] %in% d[[stream]], ]
  if (!nrow(b) || abs(sum(d$value) - 1) > 0.10) return(NULL)
  stopifnot(nrow(b) == 1L, b$unit == "t", setequal(d$sex, c("female", "male")),
            all(d$value > 0), !anyDuplicated(d[c("age", "sex")]))
  d$value <- .translation_numbers_from_biomass(
    1000 * b$value, d$value, weight_kg(d$age - 0.5, d$sex)
  )
  d$measure <- "numbers_at_age"
  d$basis <- "numbers"
  d$unit <- "fish"
  d$source_type <- "derived_tinyAM_observation"
  d$source_reference <- paste(d$source_reference, b$source_reference, "Tables D.2, D.4")
  d$transformation <- "Digitized proportions x biomass (kg) / joint-sex sum(proportion x midyear weight in kg)."
  d[d$sex == "female", ]
}))

maturity <- subset(inputs, measure == "maturity_at_age" & sex == "female")
weight <- maturity
weight$type <- "weight"
weight$measure <- "weight_at_age"
weight$unit <- "kg/fish"
weight$basis <- "weight"
weight$value <- weight_kg(weight$age - 1, "female")
weight$source_type <- "derived_tinyAM_observation"
weight$source_reference <- paste(source$assessment$assessment_url, "Tables D.2, D.4 and Appendix E.4.1")
weight$notes <- weight$transformation <- "Female January weight at predicted mean length."

translation_inputs <- rbind(numbers, weight, maturity)
obs <- database_to_tam_obs(
  source$assessment$assessment_id, translation_inputs, years = years, ages = source_ages,
  assumptions = source$assumptions
)
obs$maturity$spawn_time <- 0

## Background and comparisons ----
age_plus_group <- max(ages)
comparison_aggregates <- "ssb"
comparison_outputs <- subset(source$outputs, measure == "SSB" & sex == "female")
comparison_definitions <- list(
  ssb = list(
    status = "approximate",
    definition = "January female mature biomass, ages 1–30+ with biology through age 60",
    reason = "Figure F.27 gives posterior medians across five fixed-M runs. This fit uses the central M and weights at predicted mean length."
  )
)
background <- c(
  "### British Columbia Yellowmouth Rockfish, 2021", "", print_sources(source$assessment), "",
  "The official model fits two sexes from 1935 and pools five fixed-M runs. This preliminary female model uses the middle M (0.05), exponential initial abundance and IID age-1 recruitment with the reported log SD. Combined age-0 recruitment is not comparable.",
  "SAIO digitized age proportions from Figures F.3, F.5 and F.9, excluding marks indistinguishable from the zero line. The visible bars must sum to 0.90–1.10 across both sexes and have a matching biomass total. This leaves 23 catch years. We scale the visible bars to the whole biomass and leave unreadable ages missing.",
  "We use Trawl+ catches and the two synoptic surveys with repeated usable panels beyond three years. Aggregate CPUE, the other surveys and the native composition likelihood are omitted. Survey-specific logistic q and lognormal errors replace separate survey and age-sample likelihoods. Age rows share a biomass total.",
  "Growth and length–weight coefficients approximate midyear and January weights without length variation. Female maturity is applied directly. Figure F.27 shows the official posterior median and central 90% credible interval. These figure readings are approximate."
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
    R_settings = list(process = "iid", mu_form = ~ 1, sd = 0.9),
    F_settings = list(process = "cor_ar1", mu_form = ~ logistic(age)),
    M_settings = list(process = "off", mu_form = NULL, mu_supplied = ~ I(0.05)),
    catch_settings = list(sd_form = ~ 1),
    index_settings = list(
      q_form = ~ 0 + survey + logistic(age, by = survey),
      q_link = "log", sd_form = ~ 0 + survey
    ),
    silent = silent
  )
}
