source("analysis/comp_assessments/R/run_assessment.R")

years <- 2000:2002
ages <- 2:3
source_grid <- expand.grid(year = 1999:2003, age = 0:4)
source_grid$value <- source_grid$year * 10 + source_grid$age
source_grid$value[source_grid$year == 2001 & source_grid$age == 4] <- NA
output <- transform(source_grid,
  assessment_id = "aligned", type = "population",
  measure = "numbers_at_age", age_group = "", se = 2, lwr = value - 4,
  upr = value + 4, unit = "thousand fish", source_type = "official_table",
  source_reference = "N table", notes = "Beginning of year"
)
recruitment <- output[output$age == 0, ]
recruitment$type <- "recruitment"
recruitment$measure <- "recruitment"
recruitment$value <- 999
recruitment$source_reference <- "Native age-0 recruitment"
outputs <- rbind(output, recruitment)
before <- outputs
model_grid <- expand.grid(year = years, age = ages)
model_grid$est <- 1
model_grid$unit <- "fish"
annual <- data.frame(year = years, est = 1, unit = "fish")
fit <- list(
  dat = list(years = years, ages = ages, is_proj = rep(FALSE, 3)),
  pop = list(N = model_grid, recruitment = annual),
  rep = list(
    N = matrix(NA_real_, 3, 2, dimnames = list(year = years, age = ages)),
    R = setNames(rep(NA_real_, 3), years)
  ),
  obs_pred = list(), fixed_par = data.frame(par = "fixture", est = 1), random_par = list()
)
ref <- database_to_tam_ref("aligned", outputs, template = fit, age_plus_group = 3)
expected <- years * 10 + 2
stopifnot(
  identical(outputs, before),
  identical(ref$dat$years, years), identical(ref$dat$ages, ages),
  nrow(ref$pop$N) == 6L,
  all(ref$pop$N$year %in% years), all(ref$pop$N$age %in% ages),
  all(ref$pop$recruitment$est == expected),
  all(ref$pop$recruitment$unit == "thousand fish"),
  all(ref$pop$recruitment$se == 2),
  all(ref$rep$R == expected),
  all(attr(ref, "native_pop")$recruitment$est == 999),
  all(attr(ref, "native_pop")$recruitment$age == 0),
  all(grepl("same calendar year", ref$pop$recruitment$notes)),
  ref$comparison_scales[["recruitment"]] == 1e-3,
  is.na(ref$pop$N$est[ref$pop$N$year == 2001 & ref$pop$N$age == 3]),
  all(is.na(ref$pop$N$se[ref$pop$N$age == 3]))
)

# A comparison may start one age later than the model. Dashboard series
# must still use the model's recruitment age and all modeled ages.
extended <- fit
extended$pop$N$est <- 1000 * extended$pop$N$age
extended$pop$abundance <- annual
extended$pop$ssb <- transform(annual, unit = "kg")
extended$pop$S <- transform(extended$pop$N, unit = "kg")
spawning <- transform(output, type = "biomass", measure = "mature_biomass_at_age", unit = "t")
restricted <- database_to_tam_ref("aligned", rbind(outputs, spawning), template = extended,
  comparison_definitions = list(recruitment = list(ages = 3L),
                                abundance = list(ages = 3L), ssb = list(ages = 3L)))
paired <- subset(tinyAM:::.reference_pairs(extended, restricted),
  metric %in% c("recruitment", "abundance", "ssb"))
stopifnot(
  nrow(paired) == 9L, all(paired$source == paired$year * 10 + 3),
  all(paired$tinyAM == 3), all(restricted$pop$recruitment$est == expected),
  all(restricted$pop$abundance$est == 2 * expected + 1),
  all(restricted$pop$ssb$est == 2 * expected + 1)
)

# A derived common-definition series takes precedence over an aggregate native row
# when both otherwise map to the same fitted grid cell.
output$region <- NA_character_
native_numbers <- output[output$year == 2000 & output$age == 2, , drop = FALSE]
native_numbers$value <- 1234
native_numbers$region <- "2J3KL"
derived_numbers <- native_numbers
derived_numbers$value <- 5678
derived_numbers$source_type <- "derived_source_output"
derived_numbers$region <- NA_character_
duplicate_numbers <- rbind(output, native_numbers, derived_numbers)
derived_ref <- database_to_tam_ref("aligned", duplicate_numbers, template = fit)
stopifnot(
  derived_ref$pop$N$est[derived_ref$pop$N$year == 2000 &
    derived_ref$pop$N$age == 2] == 5678,
  all(c(1234, 5678) %in% attr(derived_ref, "native_pop")$N$est),
  all(c(1234, 5678) %in% attr(derived_ref, "source_pop")$N$est)
)
differences <- tinyAM:::.reference_pairs(fit, ref)
r <- differences[differences$metric == "recruitment", ]
stopifnot(
  all(r$source == expected), all(r$year == years),
  all(r$comparison_status == "matched"),
  identical(
    tinyAM::tidy_tam(model_list = list(Official = ref))$pop$recruitment$est,
    ref$pop$recruitment$est
  )
)

singleton_labels <- outputs
singleton_labels$age_group <- as.character(singleton_labels$age)
labelled_ref <- database_to_tam_ref("aligned", singleton_labels, template = fit)
stopifnot(all(labelled_ref$pop$recruitment$est == expected))

# Missing official N at the requested recruitment age stays missing, never shifted.
missing <- outputs[!(outputs$year == 2001 & outputs$age == 2), ]
ref_missing <- database_to_tam_ref("aligned", missing, template = fit, age_plus_group = 3)
missing_differences <- tinyAM:::.estimate_differences(tinyAM:::.reference_pairs(fit, ref_missing))
missing_recruitment <- missing_differences[missing_differences$metric == "recruitment" &
  missing_differences$year == 2001, ]
stopifnot(
  is.na(ref_missing$pop$recruitment$est[ref_missing$pop$recruitment$year == 2001]),
  is.na(missing_recruitment$source), is.na(missing_recruitment$percent_difference)
)
no_n <- outputs[outputs$type == "recruitment", ]
ref_no_n <- database_to_tam_ref("aligned", no_n, template = fit)
stopifnot(
  all(is.na(ref_no_n$pop$recruitment$est)),
  all(attr(ref_no_n, "native_pop")$recruitment$est == 999)
)

# Reference dimensions cannot silently differ from the fitted template.
for (arguments in list(
  list(years = 1999:2002), list(ages = 1:3),
  list(years = c(2000, 2002)), list(ages = c(2, 2))
)) {
  error <- tryCatch(
    do.call(
      database_to_tam_ref,
      c(list(assessment_id = "aligned", outputs = outputs, template = fit), arguments)
    ),
    error = identity
  )
  stopifnot(inherits(error, "error"))
}
observations <- list(
  catch = data.frame(year = 2000:2003, age = 2, obs = 1, unit = "thousand fish"),
  index = data.frame(year = 2000:2003, age = 2, obs = 1, unit = "index", survey = "Survey", samp_time = .5)
)
standalone <- database_to_tam_ref("aligned", outputs, obs = observations,
  years = 2000:2003, ages = 2:3, terminal_year = 2002)
stopifnot(identical(standalone$dat$is_proj, c(FALSE, FALSE, FALSE, TRUE)),
  all(vapply(standalone$obs_pred, function(z) identical(z$is_proj, z$year > 2002), logical(1))),
  all(is.na(standalone$obs_pred$index$q)), all(is.na(standalone$obs_pred$index$q_unit)),
  is.null(standalone$opt), is.null(standalone$obj), nrow(standalone$fixed_par) == 0L)
cat("Central reference alignment and standalone reporting-schema tests passed.\n")
