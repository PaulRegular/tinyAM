assessment_id <- "ices_saithe_north_sea_2026"
source_data <- read_assessment(assessment_id, database)
translated <- .prepare_stock(source_data)
dat <- translated$dat
par <- tinyAM::make_par(dat)

inputs <- source_data$inputs
outputs <- source_data$outputs
m_expected <- c(.384, .335, .294, .259, .232, .212)
m_actual <- vapply(translated$spec$ages, function(age) {
  unique(translated$obs$pop_covariates$M_assumption[
    translated$obs$pop_covariates$age == age
  ])
}, numeric(1))
accepted_f_9plus <- outputs[
  outputs$type == "mortality" &
    outputs$measure == "fishing_mortality_at_age" &
    !is.na(outputs$age_group) & outputs$age_group == "9+" &
    outputs$year %in% translated$spec$years,
  c("year", "value")
]
comparison_f_10plus <- translated$comparison$comparison_outputs[
  translated$comparison$comparison_outputs$type == "mortality" &
    translated$comparison$comparison_outputs$measure == "fishing_mortality_at_age" &
    !is.na(translated$comparison$comparison_outputs$age_group) &
    translated$comparison$comparison_outputs$age_group == "10+" &
    translated$comparison$comparison_outputs$year %in% translated$spec$years,
  c("year", "value")
]

stopifnot(
  tinyAM::check_tam_data(translated$obs),
  identical(translated$spec$years, 1967:2025),
  identical(translated$spec$ages, 3:8),
  identical(translated$comparison$age_plus_group, 8L),
  nrow(translated$obs$catch) == 59L * 8L,
  nrow(translated$obs$weight) == 59L * 8L,
  nrow(translated$obs$maturity) == 59L * 8L,
  nrow(translated$obs$index) == 34L * 6L,
  all(translated$obs$index$samp_time == .75),
  setequal(unique(translated$obs$index$survey), "NS-IBTS Q3-Q4"),
  sum(inputs$type == "index" &
    inputs$measure == "relative_biomass_index") == 26L,
  !any(translated$obs$index$survey == "Combined commercial trawl CPUE"),
  isTRUE(all.equal(m_actual, m_expected)),
  identical(dat$N_settings$process, "iid"),
  identical(dat$N_settings$init, "free"),
  identical(dat$F_settings$process, "cor_rw"),
  identical(dat$F_settings$mean_ages, 4:7),
  identical(dat$M_settings$process, "off"),
  is.null(translated$spec$start_par),
  identical(dim(par$log_f), c(59L, 6L)),
  length(par$log_n0) == 5L,
  all(is.finite(par$log_f)),
  all(is.finite(par$log_n0)),
  nrow(accepted_f_9plus) == 59L,
  nrow(comparison_f_10plus) == 59L,
  identical(accepted_f_9plus$year, comparison_f_10plus$year),
  isTRUE(all.equal(accepted_f_9plus$value, comparison_f_10plus$value)),
  !anyNA(translated$comparison$comparison_outputs$year),
  grepl("omitted from the fit", paste(translated$background, collapse = " "))
)

catch <- translated$obs$catch
expected_plus_catch <- tapply(catch$obs[catch$age >= 8], catch$year[catch$age >= 8], sum)
prepared_plus_catch <- dat$obs$catch[dat$obs$catch$age == 8, ]
# Independently sum source numbers (thousands) and weight F for the 8+ group.
older <- function(x, quantity) {
  rows <- x[x$measure == quantity & x$age %in% 8:10 & x$year %in% dat$years, ]
  stopifnot(nrow(rows) == 3 * length(dat$years), !anyDuplicated(rows[c("year", "age")]),
    all(is.finite(rows$value)), all(rows$value > 0))
  rows[order(rows$year, rows$age), ]
}
n <- older(outputs, "numbers_at_age")
f <- older(translated$comparison$comparison_outputs, "fishing_mortality_at_age")
expected_plus_N <- as.numeric(tapply(n$value, n$year, sum))
expected_plus_F <- as.numeric(tapply(n$value * f$value, n$year, sum)) / expected_plus_N
stopifnot(
  nrow(dat$obs$catch) == 59L * 6L,
  setequal(dat$plus_ages, 8:10),
  isTRUE(all.equal(
    unname(prepared_plus_catch$obs),
    as.numeric(expected_plus_catch[as.character(prepared_plus_catch$year)])
  ))
)

cat("North Sea saithe translation structure passed.\n")

ref <- tinyAM:::.database_to_tam_ref(assessment_id, translated$comparison$comparison_outputs,
  obs = translated$obs, years = translated$spec$years, ages = translated$spec$ages,
  age_plus_group = translated$comparison$age_plus_group, assumptions = source_data$assumptions
)
tiny <- expand.grid(year = translated$spec$years, age = translated$spec$ages)
tiny$est <- 1
cells <- tinyAM:::.assessment_age_comparison_cells(ref$pop$F, tiny, translated$spec$ages)
stopifnot(
  nrow(cells$rows) == 59L * 6L,
  sum(cells$rows$age == "8") == 59L,
  !any(cells$rows$age %in% c("9", "10")),
  isTRUE(all.equal(
    unname(ref$pop$F$est[ref$pop$F$age == 8]),
    unname(expected_plus_F)
  )),
  isTRUE(all.equal(
    unname(ref$pop$N$est[ref$pop$N$age == 8]),
    expected_plus_N
  ))
)
cat("Catch and reference F consistently use the age-8 plus group; initial states use package defaults.\n")
