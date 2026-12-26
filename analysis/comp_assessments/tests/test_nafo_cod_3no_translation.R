source("analysis/comp_assessments/tests/helper_stock.R")

record <- read_assessment("nafo_cod_3no_2021", read_database())
stock <- .test_stock(record)
catch <- stock$obs$catch

# Age 12 shares F with ages 6-9 before the closure and ages 10-11 afterwards.
groups <- function(y) {
  d <- subset(catch, year == y)
  as.character(d$F_group[match(6:12, d$age)])
}
stopifnot(
  identical(stock$years, 1960:2019),
  identical(stock$ages, 3:12),
  identical(groups(1993), paste("directed", c(6, 6, 6, 6, 10, 11, 6))),
  identical(groups(1994), paste("moratorium", c(6:10, 10, 10))),
  identical(stock$settings$F_settings$mean_ages, 6:9),
  all(stock$obs$index$obs > 0),
  all(stock$obs$pop_covariates$M_assumption == 0.2)
)

# The source reports two age ranges for each aggregate. Keep one per year.
outputs <- stock$comparison_outputs
for (metric in c("total_biomass", "Fbar")) {
  d <- subset(outputs, measure == metric)
  target <- if (metric == "total_biomass") "3+" else "6-9"
  expected <- subset(record$outputs, measure == metric & age_group == target)
  stopifnot(
    nrow(d) > 0, !anyDuplicated(d$year), all(d$age_group == target),
    setequal(d$year, expected$year),
    identical(d$value, expected$value[match(d$year, expected$year)])
  )
}

cat("NAFO 3NO cod fishing mortality groups and comparison age ranges passed.\n")
