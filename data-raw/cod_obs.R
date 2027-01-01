
library(tinyAM) # for cut_years and cut_ages functions

## Re-work small sub-set of inputs for the Northern Cod Assessment Model into TAM structure
# 2026 assessment inputs from PaulRegular/NCAM at 7cfe2f65cc56274d7260fbebebcb23287da6e921.
inputs <- NCAM::inputs

catch <- as.data.frame.table(inputs$catch.num, responseName = "obs", stringsAsFactors = FALSE)
catch$age <- as.numeric(catch$age)
catch$year <- as.numeric(catch$year)
catch$unit <- "thousand fish"

index <- inputs$index |>
  subset(select = c("year", "age", "index"))
names(index)[names(index) == "index"] <- "obs"
index$survey <- "Fall 2J3KL"
index$samp_time <- 0.8
index$q_block <- cut_ages(index$age, c(min(index$age):6, max(index$age)))
index$obs <- index$obs * 12048556 / 1000 # use number of trawl units to bump up to total abundance
index$unit <- "thousand fish"

weight <- inputs$pwts[, c("year", "age", "weight")]
names(weight)[names(weight) == "weight"] <- "obs"
weight$unit <- "kg"

maturity <- inputs$mats[
  inputs$mats$year <= max(catch$year),
  c("year", "age", "mat")
]
names(maturity)[names(maturity) == "mat"] <- "obs"


# Label pre-moratorium, limited fishing gear + rec, closed, stewardship + rec / post-moratorium blocks
pop_covariates <- catch[c("year", "age")]
catch$F_y_block <- cut_years(catch$year, c(min(catch$year), 1992, 1998, 2002, 2006, 2023, max(catch$year)))
catch$F_a_block <- cut_ages(catch$age, seq(min(catch$age), max(catch$age), 2))
pop_covariates$M_a_block <- cut_ages(pop_covariates$age, c(0, 2, 5, 8, 20))


## Allometric M: sensu Cadigan, Rideout & Regular (2022), NAFO SCR 22/039
## Ocean-fish weight exponent from Lorenzen (1996).
allometric_b <- -0.305
reference_M <- 0.30
reference_ages <- 5:14

i_ref <- weight$age %in% reference_ages &
  is.finite(weight$obs) &
  weight$obs > 0

M0 <- reference_M /
  mean(weight$obs[i_ref]^allometric_b)

pop_covariates$allometric_M_assumption <-
  (M0 * weight$obs^allometric_b)[match(
    paste(pop_covariates$year, pop_covariates$age), paste(weight$year, weight$age)
  )]
# plot(pop_covariates$age, pop_covariates$allometric_M_assumption, log = "y", xlab = "age", ylab = "Allometric M")

# Keep January weights for stock biomass and the allometric M calculation.
# NCAM uses midyear weights for catch biomass at the same ages and years.
weight <- rbind(
  transform(weight, type = "stock"),
  transform(weight, obs = inputs$pwts$midyw, type = "catch")
)

## Impose consistent year range
pop_covariates <- pop_covariates[pop_covariates$year >= min(catch$year) &
                                   pop_covariates$year <= max(catch$year), ]
maturity <- maturity[maturity$year >= min(catch$year) &
                       maturity$year <= max(catch$year), ]
weight <- weight[weight$year >= min(catch$year) &
                   weight$year <= max(catch$year), ]
index <- index[index$year >= min(catch$year) &
                 index$year <= max(catch$year), ]
index <- index[order(index$survey, index$year, index$age), ]
rownames(index) <- NULL
pop_covariates <- pop_covariates[c("year", "age", "allometric_M_assumption", "M_a_block")]

# Spring acoustic capelin biomass index and its measurement SE, both in tonnes.
# Keep the original survey years and leave years without a survey missing.
acoustic <- inputs$covariates
stopifnot(!anyDuplicated(acoustic$year))
spring <- match(pop_covariates$year, acoustic$year)
pop_covariates$capelin <- acoustic$index_cap[spring]
pop_covariates$capelin_sd <- acoustic$cv_cap[spring] * pop_covariates$capelin

cod_obs <- as_tam_data(
  list(
    catch = catch,
    index = index,
    weight = weight,
    maturity = maturity,
    pop_covariates = pop_covariates
  )
)

usethis::use_data(cod_obs, overwrite = TRUE)
