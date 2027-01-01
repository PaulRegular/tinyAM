.compare_fixture <- function(fit, reference, ...) {
  fixture_unit <- function(metric) {
    if (metric %in% c("N", "recruitment", "abundance")) return("fish")
    if (metric %in% c("F", "M", "F_bar", "M_bar")) return("per year")
    "kg"
  }
  measures <- c(
    N = "numbers_at_age", F = "fishing_mortality_at_age",
    M = "natural_mortality_at_age", recruitment = "recruitment",
    abundance = "total_numbers", biomass = "total_biomass", ssb = "SSB",
    B = "biomass_by_age_group", F_bar = "Fbar"
  )
  rows <- lapply(names(reference$pop), function(metric) {
    x <- reference$pop[[metric]]
    if (is.null(x)) {
      return(NULL)
    }
    data.frame(
      assessment_id = "fixture",
      type = if (metric %in% c("N", "abundance")) "population" else if (metric %in% c("F", "M", "F_bar")) "mortality" else if (metric == "recruitment") "recruitment" else "biomass",
      measure = measures[[metric]], year = x$year,
      age = if (is.null(x$age)) NA else x$age,
      age_group = if (is.null(x$age_group)) "" else x$age_group,
      value = x$est, se = NA_real_, lwr = NA_real_, upr = NA_real_,
      unit = if (is.null(x$unit)) fixture_unit(metric) else x$unit,
      source_type = if (is.null(x$source_type)) "fixture" else x$source_type, source_reference = "fixture", notes = ""
    )
  })
  fit$dat$obs$weight <- data.frame(unit = "kg")
  for (metric in names(fit$pop)) {
    if (is.null(fit$pop[[metric]]) || !is.null(fit$pop[[metric]]$unit)) next
    fit$pop[[metric]]$unit <- fixture_unit(metric)
  }
  fit$rep <- fit$obs_pred <- fit$random_par <- list()
  fit$fixed_par <- data.frame()
  ref <- .database_to_tam_ref("fixture", do.call(rbind, rows),
    template = fit, comparison_scales = reference$comparison_scales, ...
  )
  .estimate_differences(.reference_pairs(fit, ref))
}

test_that("annual comparisons use shared ages, spawning time and reported sources", {
  years <- 2000:2002
  n <- expand.grid(year = years, age = 0:3)
  n$est <- rep(c(100, 50, 10, 20), each = 3)
  f <- n
  f$est <- rep(c(0, 0, 0.1, 0.4), each = 3)
  tiny_n <- n[n$age %in% 2:3, ]
  fit <- list(
    dat = list(
      years = years, ages = 2:3, W = matrix(2, 3, 2), P = matrix(0.5, 3, 2),
      F_settings = list(mean_ages = 2:3), M_settings = list(mean_ages = 2:3)
    ),
    pop = list(
      N = tiny_n, F = f[f$age %in% 2:3, ],
      recruitment = data.frame(year = years, est = 10),
      abundance = data.frame(year = years, est = 30),
      biomass = data.frame(year = years, est = 60),
      ssb = data.frame(year = years, est = 30),
      F_bar = data.frame(year = years, est = 0.3)
    )
  )
  reference <- list(pop = list(
    N = n, F = f, recruitment = data.frame(year = years, age = 0L, est = 100),
    abundance = data.frame(year = years, est = 180),
    ssb = data.frame(year = years, est = 999),
    F_bar = data.frame(year = years, est = 0.25)
  ), comparison_scales = c(
    N = 1, F = 1, recruitment = 1, abundance = 1,
    biomass = 1, ssb = 1, F_bar = 1
  ))
  original <- reference
  x <- .compare_fixture(fit, reference)
  expect_identical(reference, original)
  expect_true(all(x$comparison_status[x$metric == "recruitment"] == "matched"))
  expect_true(all(x$percent_difference[x$metric == "recruitment"] == 0))
  expect_true(all(x$source[x$metric == "abundance"] == 30))
  expect_true(all(x$source[x$metric == "biomass"] == 60))
  expect_true(all(x$source[x$metric == "ssb"] == 30))
  expect_true(all(abs(x$source[x$metric == "F_bar"] - 0.3) < 1e-12))
  expect_true(all(x$percent_difference[x$metric == "N"] == 0))
  # Only plotted values contributing to the selected ages and years get a flag.
  plotted <- reference
  plotted$pop$N$source_type <- ifelse(n$year == 2001 & n$age %in% c(0, 3),
                                      "digitized", "official_table")
  z <- .compare_fixture(fit, plotted)
  expect_identical(which(z$figure_derived),
                      which(z$year == 2001 & ((z$metric == "N" & z$age == "3") |
                        z$metric %in% c("abundance", "biomass", "ssb", "F_bar"))))
  summary <- .assessment_comparison_summary(z, "fixture")
  expect_true(setequal(summary$metric[which(summary$figure_derived)],
                     c("N", "abundance", "biomass", "ssb", "F_bar")))

  # Numerical medians with graph-read limits retain their numerical point source.
  plotted$pop$N$source_type <- "official_document"
  expect_true(!any(.compare_fixture(fit, plotted)$figure_derived, na.rm = TRUE))
  grouped <- reference
  grouped$pop$F <- data.frame(year = years, age = NA_integer_, age_group = "2-3",
                             est = 0.3, source_type = c("official_table", "digitized", "official_table"))
  z <- .compare_fixture(fit, grouped, comparison_age_groups = list(F = list(`2-3` = 2:3)),
                        comparison_definitions = list(F_bar = list(weight_groups = TRUE)))
  expect_identical(z$year[z$metric == "F_bar" & z$figure_derived], 2001L)
  expect_identical(z$year[z$metric == "F" & z$figure_derived], 2001L)

  # A native total is safe only when the recipe verifies its age range.
  totals <- list(pop = list(
    abundance = data.frame(year = years, est = 30, age_group = "2+", source_type = "digitized"),
    biomass = data.frame(year = years, est = 60, source_type = "official_table")
  ), comparison_scales = reference$comparison_scales)
  reported <- function(x, enabled) {
    .compare_fixture(fit, x, comparison_aggregates = c("abundance", "biomass"),
      comparison_definitions = list(
        abundance = list(use_reported = enabled, status = "approximate"),
        biomass = list(use_reported = enabled, status = "approximate")))
  }
  z <- reported(totals, TRUE)
  expect_true(sum(z$metric == "abundance" & z$figure_derived, na.rm = TRUE) == 3)
  expect_true(all(z$percent_difference[z$metric %in% c("biomass", "abundance")] == 0))
  expect_true(!any(z$figure_derived[z$metric == "biomass"]))
  expect_true(!any(is.finite(reported(totals, FALSE)$source)))
  totals$pop$abundance$age_group <- "3+"
  z <- reported(totals, TRUE)
  expect_true(!any(is.finite(z$source[z$metric == "abundance"])))

  timed_fit <- fit
  timed_fit$dat$spawn_time <- matrix(.25, length(timed_fit$dat$years), length(timed_fit$dat$ages))
  timed_comparison <- .compare_fixture(timed_fit, reference)
  expect_true(all(timed_comparison$comparison_status[timed_comparison$metric == "ssb"] == "non_equivalent"))
  expect_true(all(is.na(timed_comparison$percent_difference[timed_comparison$metric == "ssb"])))
  # Official N without official mortality cannot supply spawning-time survival.
  timed_reference <- reference
  timed_reference$pop$M <- f
  timed_reference$pop$M$est <- .2
  timed_reference$comparison_scales <- reference$comparison_scales
  timed_reference$comparison_scales["M"] <- 1
  timed_source <- .compare_fixture(timed_fit, timed_reference)
  expected_ssb <- 10 * exp(-(.1 + .2) * .25) + 20 * exp(-(.4 + .2) * .25)
  expect_true(all(abs(timed_source$source[timed_source$metric == "ssb"] - expected_ssb) < 1e-12))
  expect_true(all(timed_source$comparison_status[timed_source$metric == "ssb"] == "matched"))
  incomplete <- timed_reference
  incomplete$pop$M <- incomplete$pop$M[!(incomplete$pop$M$year == 2001 & incomplete$pop$M$age == 3), ]
  partial <- .compare_fixture(timed_fit, incomplete)
  expect_true(!2001 %in% partial$year[partial$metric == "ssb"])
  hidden <- timed_fit
  hidden$dat$plus_ages <- 3:4
  hidden_comparison <- .compare_fixture(hidden, timed_reference)
  expect_true(all(hidden_comparison$comparison_status[hidden_comparison$metric == "ssb"] == "non_equivalent"))
  reference$pop$recruitment$age <- 2L
  reference$pop$recruitment$est <- 10
  x <- .compare_fixture(fit, reference)
  expect_true(all(x$percent_difference[x$metric == "recruitment"] == 0))
  reference$pop$N$unit <- "million fish"
  reference$pop$N$est <- reference$pop$N$est / 1e6
  x <- .compare_fixture(fit, reference)
  expect_true(all(x$source[x$metric == "abundance"] == 30))
  expect_true(all(x$percent_difference[x$metric == "N"] == 0))
  reference <- original
  reference$pop$recruitment$age <- NULL
  reference$pop$recruitment$est <- 10
  x <- .compare_fixture(fit, reference,
    assumptions = data.frame(setting = "recruitment_age", value = "2")
  )
  expect_true(all(x$percent_difference[x$metric == "recruitment"] == 0))

  # Incomplete age coverage must never produce a partial annual total.
  reference$pop$N <- n[!(n$year == 2001 & n$age == 3), ]
  x <- .compare_fixture(fit, reference)
  expect_true(!2001 %in% x$year[x$metric == "abundance"])
  reference$pop$N <- NULL
  x <- .compare_fixture(fit, reference)
  expect_true(x$comparison_status[x$metric == "abundance"] == "non_equivalent")
  expect_true(x$comparison_status[x$metric == "ssb"] == "non_equivalent")
  expect_true(x$comparison_status[x$metric == "F_bar"] == "non_equivalent")
  x <- .compare_fixture(fit, reference,
    comparison_aggregates = "ssb"
  )
  expect_equal(x$comparison_status[x$metric == "ssb"], rep("matched", length(years)))
  expect_true(all(x$source[x$metric == "ssb"] == 999))
  expect_match(x$definition[x$metric == "ssb"], "Reported aggregate female SSB")
  expect_true(x$comparison_status[x$metric == "F_bar"] == "non_equivalent")
})

test_that("comparison summaries handle zero references and near-constant series", {
  years <- 2000:2002
  # Zero official values still contribute to absolute differences, not percentages.
  example <- data.frame(
    metric = "N", year = rep(years, 2), age = rep(2:3, each = 3),
    source = c(0, 1, 2, 100, 101, 102),
    tinyAM = c(2, 1, 0, 102, 101, 100),
    percent_difference = c(NA, 0, -100, 2, 0, -100 * 2 / 102)
  )
  summary <- .assessment_comparison_summary(example, "test")
  expect_true(summary$n == 6L)
  expect_true(summary$mean_absolute_difference == 8 / 6)
  expect_true(abs(summary$trend_correlation + 1) < 1e-12)
  flat <- data.frame(
    metric = "M_bar", year = years, age = NA_integer_,
    source = 0.2 + c(-2, 0, 2) * .Machine$double.eps,
    tinyAM = 0.2 + c(1, -2, 1) * .Machine$double.eps,
    percent_difference = 0, comparison_status = "matched",
    definition = "N-weighted M", reason = "", unit = "per year"
  )
  expect_true(is.na(.assessment_comparison_summary(flat, "test")$trend_correlation))
})

test_that("reported age groups match only explicit sums or abundance-weighted rates", {
  # Explicit display-age mappings keep report groups distinct from the model plus group.
  ages <- 1:15
  years <- 2000:2001
  tiny_n <- expand.grid(year = years, age = ages)
  tiny_n$est <- tiny_n$age * 1e9
  tiny_bio <- tiny_n
  tiny_bio$est <- tiny_bio$age * 1000
  accepted_n <- expand.grid(year = years, age = 1:10)
  accepted_n$age_group <- NA_character_
  accepted_n$est <- NA_real_
  for (year in years) {
    for (age in 1:9) {
      row <- accepted_n$year == year & accepted_n$age == age
      accepted_n$est[row] <- tiny_n$est[tiny_n$year == year & tiny_n$age == age] / 1e9
    }
    row <- accepted_n$year == year & accepted_n$age == 10
    accepted_n$age_group[row] <- "10+"
    accepted_n$est[row] <- sum(tiny_n$est[tiny_n$year == year & tiny_n$age %in% 10:15]) / 1e9
  }
  accepted_n$unit <- "billion fish"
  accepted_bio <- data.frame(
    year = years, age_group = "3+", est = vapply(years, function(year) {
      sum(tiny_bio$est[tiny_bio$year == year & tiny_bio$age %in% 3:15]) / 1e6
    }, numeric(1)), unit = "thousand t", stringsAsFactors = FALSE
  )
  accepted_ssb <- data.frame(year = years, est = 100, unit = "thousand t")
  accepted_rec <- data.frame(year = years, age = 1, est = 1, unit = "million fish")
  fit_grouped <- list(
    dat = list(years = years, ages = ages),
    pop = list(
      N = tiny_n,
      abundance = aggregate(est ~ year, tiny_n, sum),
      B = tiny_bio,
      ssb = data.frame(year = years, est = 100),
      recruitment = data.frame(year = years, age = 1, est = 1e6)
    )
  )
  ref_grouped <- list(pop = list(
    N = accepted_n, B = accepted_bio, ssb = accepted_ssb,
    recruitment = accepted_rec
  ))
  attr(ref_grouped, "source_pop") <- ref_grouped$pop
  ref_grouped$comparison_scales <- c(
    N = 1e-9, abundance = 1e-9, recruitment = 1e-6,
    B = 1e-6, ssb = 1e-6
  )
  grouped <- .compare_fixture(
    fit_grouped, ref_grouped,
    comparison_age_groups = list(
      N = list("10+" = 10:15),
      B = list("3+" = 3:15)
    ), comparison_aggregates = "ssb",
    comparison_definitions = list(ssb = list(
      status = "approximate",
      definition = "Spawning-time source SSB versus begin-year tinyAM SSB",
      reason = "The within-year survival adjustment differs."
    ))
  )
  n_group <- grouped[grouped$metric == "N" & grouped$age == "10+", ]
  n_age <- grouped[grouped$metric == "N" & grouped$age == "10", ]
  abundance <- grouped[grouped$metric == "abundance", ]
  bio_group <- grouped[grouped$metric == "B" & grouped$age == "3+", ]
  ssb_comparison <- grouped[grouped$metric == "ssb", ]
  expect_true(nrow(n_group) == length(years))
  expect_true(all(n_group$comparison_status == "matched"))
  expect_true(all(n_group$source == n_group$tinyAM))
  expect_true(grepl("10-15", n_group$definition[1L], fixed = TRUE))
  expect_true(nrow(n_age) == 0L)
  expect_true(nrow(abundance) == length(years))
  expect_true(all(abundance$source == abundance$tinyAM))
  expect_true(grepl("explicit reported age groups", abundance$definition[1L], fixed = TRUE))
  expect_true(nrow(bio_group) == length(years))
  expect_true(all(bio_group$source == bio_group$tinyAM))
  expect_true(all(ssb_comparison$comparison_status == "approximate"))
  expect_true(grepl("survival adjustment", ssb_comparison$reason[1L], fixed = TRUE))

  grouped_rate_cells <- .assessment_age_comparison_cells(
    source = data.frame(
      year = 2020L, age = "2-3", age_group = "2-3", est = 0.5
    ),
    tiny = data.frame(year = 2020L, age = 2:3, est = c(0.2, 0.8)),
    ages = 2:3,
    groups = list(`2-3` = 2:3),
    group_weights = data.frame(year = 2020L, age = 2:3, est = c(9, 1)),
    group_aggregation = "n_weighted_mean"
  )
  unweighted_rate_cells <- .assessment_age_comparison_cells(
    source = data.frame(
      year = 2020L, age = "2-3", age_group = "2-3", est = 0.5
    ),
    tiny = data.frame(year = 2020L, age = 2:3, est = c(0.2, 0.8)),
    ages = 2:3,
    groups = list(`2-3` = 2:3),
    group_aggregation = "n_weighted_mean"
  )
  expect_true(nrow(grouped_rate_cells$rows) == 1L)
  expect_true(abs(grouped_rate_cells$rows$tinyAM - 0.26) < 1e-12)
  expect_true(grepl("official-N-weighted mean", grouped_rate_cells$rows$definition, fixed = TRUE))
  expect_true(is.null(unweighted_rate_cells$rows))
  expect_true(grepl("Official N-at-age weights are required", unweighted_rate_cells$reason, fixed = TRUE))

  unmapped <- .compare_fixture(fit_grouped, ref_grouped)
  expect_true(unmapped$comparison_status[unmapped$metric == "N"] == "non_equivalent")
  expect_true(all(is.na(unmapped$source[unmapped$metric == "N"])))
  expect_true(unmapped$comparison_status[unmapped$metric == "abundance"] == "non_equivalent")

  grouped_output <- data.frame(
    assessment_id = "grouped",
    type = "biomass",
    measure = "biomass_by_age_group",
    year = 2020L,
    age = NA_integer_,
    age_group = "3+",
    value = 10,
    se = NA_real_,
    lwr = NA_real_,
    upr = NA_real_,
    unit = "thousand t",
    source_type = "official_table",
    source_reference = "Table",
    notes = "Reported 3+ biomass.",
    stringsAsFactors = FALSE
  )
  template <- list(
    dat = list(years = 2020L, ages = 1:15, is_proj = FALSE),
    pop = list(),
    rep = list(),
    obs_pred = list(),
    fixed_par = data.frame(par = character(), coef = character(), est = numeric()),
    random_par = list()
  )
  grouped_ref <- .database_to_tam_ref(
    "grouped", grouped_output,
    years = 2020L, ages = 1:15,
    age_plus_group = 15L, template = template
  )
  expect_true(nrow(grouped_ref$pop$B) == 15L)
  expect_true(all(is.na(grouped_ref$pop$B$est)))
  expect_true(attr(grouped_ref, "native_pop")$B$age_group == "3+")
})

test_that("recruitment, grouped ages and projections use the reference grid", {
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
  ref <- .database_to_tam_ref("aligned", outputs, template = fit, age_plus_group = 3)
  expected <- years * 10 + 2
  expect_identical(outputs, before)
  expect_identical(ref$dat$years, years)
  expect_identical(ref$dat$ages, ages)
  expect_true(nrow(ref$pop$N) == 6L)
  expect_true(all(ref$pop$N$year %in% years))
  expect_true(all(ref$pop$N$age %in% ages))
  expect_true(all(ref$pop$recruitment$est == expected))
  expect_true(all(ref$pop$recruitment$unit == "thousand fish"))
  expect_true(all(ref$pop$recruitment$se == 2))
  expect_true(all(ref$rep$R == expected))
  expect_true(all(attr(ref, "native_pop")$recruitment$est == 999))
  expect_true(all(attr(ref, "native_pop")$recruitment$age == 0))
  expect_true(all(grepl("same calendar year", ref$pop$recruitment$notes)))
  expect_true(ref$comparison_scales[["recruitment"]] == 1e-3)
  expect_true(is.na(ref$pop$N$est[ref$pop$N$year == 2001 & ref$pop$N$age == 3]))
  expect_true(all(is.na(ref$pop$N$se[ref$pop$N$age == 3])))

  # A comparison may start one age later than the model. Dashboard series
  # must still use the model's recruitment age and all modeled ages.
  extended <- fit
  extended$pop$N$est <- 1000 * extended$pop$N$age
  extended$pop$abundance <- annual
  extended$pop$ssb <- transform(annual, unit = "kg")
  extended$pop$S <- transform(extended$pop$N, unit = "kg")
  spawning <- transform(output, type = "biomass", measure = "mature_biomass_at_age", unit = "t")
  restricted <- .database_to_tam_ref("aligned", rbind(outputs, spawning), template = extended,
    comparison_definitions = list(recruitment = list(ages = 3L),
                                  abundance = list(ages = 3L), ssb = list(ages = 3L)))
  paired <- subset(.reference_pairs(extended, restricted),
    metric %in% c("recruitment", "abundance", "ssb"))
  expect_true(nrow(paired) == 9L)
  expect_true(all(paired$source == paired$year * 10 + 3))
  expect_true(all(paired$tinyAM == 3))
  expect_true(all(restricted$pop$recruitment$est == expected))
  expect_true(all(restricted$pop$abundance$est == 2 * expected + 1))
  expect_true(all(restricted$pop$ssb$est == 2 * expected + 1))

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
  derived_ref <- .database_to_tam_ref("aligned", duplicate_numbers, template = fit)
  expect_true(derived_ref$pop$N$est[derived_ref$pop$N$year == 2000 &
      derived_ref$pop$N$age == 2] == 5678)
  expect_true(all(c(1234, 5678) %in% attr(derived_ref, "native_pop")$N$est))
  expect_true(all(c(1234, 5678) %in% attr(derived_ref, "source_pop")$N$est))
  differences <- .reference_pairs(fit, ref)
  r <- differences[differences$metric == "recruitment", ]
  expect_true(all(r$source == expected))
  expect_true(all(r$year == years))
  expect_true(all(r$comparison_status == "matched"))
  expect_identical(
      tidy_tam(model_list = list(Official = ref))$pop$recruitment$est,
      ref$pop$recruitment$est
    )

  singleton_labels <- outputs
  singleton_labels$age_group <- as.character(singleton_labels$age)
  labelled_ref <- .database_to_tam_ref("aligned", singleton_labels, template = fit)
  expect_true(all(labelled_ref$pop$recruitment$est == expected))

  # Missing official N at the requested recruitment age stays missing, never shifted.
  missing <- outputs[!(outputs$year == 2001 & outputs$age == 2), ]
  ref_missing <- .database_to_tam_ref("aligned", missing, template = fit, age_plus_group = 3)
  missing_differences <- .estimate_differences(.reference_pairs(fit, ref_missing))
  paired <- subset(missing_differences, metric == "recruitment")
  expect_true(is.na(ref_missing$pop$recruitment$est[ref_missing$pop$recruitment$year == 2001]))
  expect_equal(paired$year, c(2000, 2002))
  expect_equal(paired$source, expected[c(1, 3)])
  no_n <- outputs[outputs$type == "recruitment", ]
  ref_no_n <- .database_to_tam_ref("aligned", no_n, template = fit)
  expect_true(all(is.na(ref_no_n$pop$recruitment$est)))
  expect_true(all(attr(ref_no_n, "native_pop")$recruitment$est == 999))

  # Reference dimensions cannot silently differ from the fitted template.
  for (arguments in list(
    list(years = 1999:2002), list(ages = 1:3),
    list(years = c(2000, 2002)), list(ages = c(2, 2))
  )) {
    error <- tryCatch(
      do.call(
        .database_to_tam_ref,
        c(list(assessment_id = "aligned", outputs = outputs, template = fit), arguments)
      ),
      error = identity
    )
    expect_true(inherits(error, "error"))
  }
  observations <- list(
    catch = data.frame(year = 2000:2003, age = 2, obs = 1, unit = "thousand fish"),
    index = data.frame(year = 2000:2003, age = 2, obs = 1, unit = "index", survey = "Survey", samp_time = .5)
  )
  standalone <- .database_to_tam_ref("aligned", outputs, obs = observations,
    years = 2000:2003, ages = 2:3, terminal_year = 2002)
  expect_identical(standalone$dat$is_proj, c(FALSE, FALSE, FALSE, TRUE))
  expect_true(all(vapply(standalone$obs_pred, function(z) identical(z$is_proj, z$year > 2002), logical(1))))
  expect_true(all(is.na(standalone$obs_pred$index$q)))
  expect_true(all(is.na(standalone$obs_pred$index$q_unit)))
  expect_true(is.null(standalone$opt))
  expect_true(is.null(standalone$obj))
  expect_true(nrow(standalone$fixed_par) == 0L)
})
