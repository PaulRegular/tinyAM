# The two eastern Bering Sea sole assessments report annual survey biomass
# and its standard error. Each age shares the uncertainty of the total.
.afsc_survey_log_sd <- function(inputs, years) {
  sd <- inputs[inputs$measure == "index_sd", ]
  biomass <- inputs[inputs$type == "index" & inputs$measure == "total_biomass", ]
  cv <- sd$value / biomass$value[match(sd$year, biomass$year)]
  sqrt(log1p(cv^2))[match(years, sd$year)]
}

# Align female weights, maturity and F with official numbers in each sole
# assessment. Keep the timing, scale and natural mortality in the recipe.
.afsc_sole_biology <- function(inputs, outputs, n) {
  weight <- inputs[inputs$type == "weight" & inputs$sex == "female" & is.na(inputs$survey), ]
  maturity <- inputs[inputs$type == "maturity", ]
  f <- outputs[outputs$measure == "fishing_mortality_at_age", ]
  at_age <- function(x) x$value[match(paste(n$year, n$age), paste(x$year, x$age))]
  list(weight = at_age(weight), maturity = at_age(maturity), F = at_age(f))
}

# Label the comparison copy computed from official abundance at age.
.afsc_mature_biomass <- function(rows, notes) {
  rows$type <- "biomass"
  rows$measure <- "mature_biomass_at_age"
  rows$unit <- "t"
  rows$source_type <- "derived_source_output"
  rows$notes <- notes
  rows
}
