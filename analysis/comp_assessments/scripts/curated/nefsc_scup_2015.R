## Observations ----
spec <- tinyAM::translate_assessment(source$assessment$assessment_id, database = source)
obs <- spec$data
years <- spec$years
ages <- spec$ages
surveys <- attr(obs, "translation")$selected_surveys

## Official biomass and spawning biomass at age ----
source_age_series <- function(measure, name) {
  x <- source$outputs[
    !is.na(source$outputs$measure) & source$outputs$measure == measure,
    c("year", "age", "age_group", "value"), drop = FALSE
  ]
  x$year <- as.integer(x$year)
  x$age <- suppressWarnings(as.integer(x$age))
  plus <- !is.na(x$age_group) & grepl("^[0-9]+\\+$", x$age_group)
  x$age[plus] <- as.integer(sub("\\+$", "", x$age_group[plus]))
  x$value <- as.numeric(x$value)
  names(x)[names(x) == "value"] <- name
  x[c("year", "age", name)]
}

source_n <- source_age_series("numbers_at_age", "N")
source_f <- source_age_series("fishing_mortality_at_age", "F")
source_m_values <- source$inputs[
  source$inputs$type == "M" & source$inputs$measure == "natural_mortality_at_age",
  , drop = FALSE
]
source_m <- data.frame(
  year = rep(years, each = length(ages)),
  age = rep(ages, times = length(years)),
  M = rep(as.numeric(source_m_values$value[match(ages, as.integer(source_m_values$age))]),
    times = length(years))
)
source_w <- obs$weight[c("year", "age", "obs")]
names(source_w)[3L] <- "weight"
source_p <- obs$maturity[c("year", "age", "obs")]
names(source_p)[3L] <- "maturity"
source_p$spawn_time <- obs$maturity$spawn_time
source_biology <- Reduce(function(x, y) merge(x, y, by = c("year", "age")),
  list(source_n, source_f, source_m, source_w, source_p)
)
source_biology$biomass <- source_biology$N * source_biology$weight
source_biology$ssb <- source_biology$biomass * source_biology$maturity *
  exp(-(source_biology$F + source_biology$M) * source_biology$spawn_time)

derived_comparison_rows <- function(measure, value, notes) {
  rows <- source$outputs[rep(NA_integer_, nrow(source_biology)), , drop = FALSE]
  rows$assessment_id <- source$assessment$assessment_id[[1L]]
  rows$type <- "biomass"
  rows$measure <- measure
  rows$year <- source_biology$year
  rows$age <- as.character(source_biology$age)
  rows$age_group <- ifelse(source_biology$age == max(ages), paste0(max(ages), "+"), "")
  rows$value <- value
  rows$se <- rows$lwr <- rows$upr <- NA_real_
  rows$unit <- "metric tons"
  rows$source_type <- "derived_source_output"
  rows$source_reference <- paste(
    "Derived from NEFSC Reference Document 15-08, Tables A24, A55-A57,",
    "MAT3, and fixed M assumption"
  )
  rows$notes <- notes
  rows
}

comparison_outputs <- rbind(
  source$outputs,
  derived_comparison_rows(
    "biomass_at_age", source_biology$biomass,
    "Common-definition total biomass by age: January 1 source N times translated annual weight; age 7 uses the translated 7+ weight."
  ),
  derived_comparison_rows(
    "mature_biomass_at_age", source_biology$ssb,
    "Common-definition SSB by age: source N, translated weight and maturity, with source F and M survival to the June spawning midpoint."
  )
)

## Background and comparisons ----
age_plus_group <- 7
comparison_definitions <- list(
  M = list(
    status = "matched",
    definition = "Fixed M = 0.20 per year, checked against the supplied assessment input",
    reason = "This is an input consistency check, not an estimated model comparison."
  ),
  ssb = list(
    status = "approximate",
    definition = "Common-definition SSB by age using source N and F/M with translated weight and maturity inputs",
    reason = "The translated 7+ weight and June spawning midpoint are approximations; the reported aggregate official SSB remains available as a native output."
  ),
  biomass = list(
    status = "approximate",
    definition = "Total biomass calculated from source N-at-age and translated weights",
    reason = "Age 7+ weight is reconstructed from the source ages 7-10 and fishery catch numbers."
  ),
  B = list(
    status = "approximate",
    definition = "Age-specific biomass calculated from source N-at-age and translated weights",
    reason = "Age 7+ weight is reconstructed from the source ages 7-10 and fishery catch numbers."
  )
)
background <- translation_background(source)

## Model ----
fit <- NULL
if (do_fit) {
  fit_stage <- "fit"
  fit_started <- Sys.time()
  fit <- tinyAM::fit_translation(spec, silent = silent)
}
