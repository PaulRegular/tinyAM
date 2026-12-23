source("analysis/comp_assessments/R/run_assessment.R")
source("analysis/comp_assessments/tests/helper_stock.R")

testthat::test_that("Yellowmouth uses digitized observations with a matching biomass total", {
  u <- read_assessment("dfo_yellowmouth_2021", read_database())
  original <- u
  x <- .test_stock(u)
  testthat::expect_identical(u, original)
  testthat::expect_null(x$fit)
  testthat::expect_identical(x$years, 1990:2019)
  testthat::expect_identical(x$ages, 1:30)
  testthat::expect_identical(x$source_ages, 1:60)
  y <- x$numbers
  testthat::expect_true(all(y$sex == "female" & y$unit == "fish" & y$value > 0))
  catch <- subset(y, type == "catch")
  testthat::expect_setequal(catch$year,
    setdiff(1990:2019, c(1993, 1997, 2002, 2004, 2006, 2008, 2017)))
  testthat::expect_equal(nrow(catch), 578L)
  testthat::expect_true(all(catch$age >= 3))
  testthat::expect_equal(sum(y$type == "index"), 452L)
  testthat::expect_setequal(y$year[y$survey %in% x$survey_names[1]], c(2003,2005,2007,2009,2011,2013,2017,2019))
  testthat::expect_setequal(y$year[y$survey %in% x$survey_names[2]], c(2006,2007,2008,2010,2012,2018))
  testthat::expect_true(all(y$sampling_time == 0.5))
  testthat::expect_true(all(x$obs$maturity$spawn_time == 0))

  # Scale the female share using the visible bars for both sexes.
  p <- subset(u$inputs, type == "catch" & year == 2019 & measure == "proportion_at_age")
  a <- p$age - 0.5
  kilograms <- ifelse(p$sex == "female",
    exp(-11.757) * (48.2 * (1 - exp(-.1157 * (a + 2.46))))^3.183,
    exp(-11.950) * (46.7 * (1 - exp(-.1288 * (a + 2.00))))^3.241)
  observed <- subset(y, type == "catch" & year == 2019)
  female <- subset(p, sex == "female")
  expected <- 1521e3 * female$value / sum(p$value * kilograms)
  testthat::expect_equal(observed$value[match(female$age, observed$age)], expected)
  testthat::expect_identical(x$comparison_aggregates, "ssb")
  testthat::expect_true(all(x$comparison_outputs$sex == "female"))
  testthat::expect_setequal(intersect(x$comparison_outputs$year, x$years), x$years)
})
