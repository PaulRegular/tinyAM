test_that("official estimates populate only the reported cells in the model template", {
  template_years <- 2000:2002
  template_ages <- 1:2
  template_grid <- expand.grid(year = template_years, age = template_ages)
  template_pop <- list(
    ssb = data.frame(
      year = template_years, est = NA_real_, se = NA_real_,
      se_scale = NA_character_, lwr = NA_real_, upr = NA_real_,
      is_proj = FALSE
    ),
    N = data.frame(template_grid, est = NA_real_, is_proj = FALSE),
    F = data.frame(template_grid, est = NA_real_, is_proj = FALSE),
    M = data.frame(template_grid, est = NA_real_, is_proj = FALSE),
    recruitment = data.frame(
      year = template_years, est = NA_real_,
      is_proj = FALSE
    )
  )
  template_pop$N$unit <- template_pop$recruitment$unit <- "fish"
  template_pop$ssb$unit <- "kg"
  template_obs <- list(
    catch = data.frame(
      year = rep(template_years, each = 2),
      age = rep(template_ages, length(template_years)),
      fleet = "fishery", obs = 10:15
    ),
    index = data.frame(
      year = rep(template_years, each = 2),
      age = rep(template_ages, length(template_years)),
      survey = "RV", obs = 20:25
    ),
    weight = data.frame(year = rep(template_years, each = 2), age = rep(template_ages, 3)),
    pop_covariates = data.frame(
      year = rep(template_years, each = 2),
      age = rep(template_ages, 3), M_assumption = 0.2
    ),
    maturity = data.frame(
      year = rep(template_years, each = 2), age = rep(template_ages, 3),
      obs = 0.5
    )
  )
  attr(template_obs, "translation") <- list(M = list(status = "fixed_numerical_input"))

  template_fit <- list(
    call = quote(fit_tam()), refit_args = list(),
    dat = list(
      obs = template_obs, years = template_years,
      ages = template_ages, is_proj = rep(FALSE, 3)
    ),
    obj = list(fn = function(x) x), opt = list(par = 1), rep = list(
      S_total = setNames(rep(NA_real_, 3), template_years),
      R = setNames(rep(NA_real_, 3), template_years),
      N = matrix(NA_real_, 3, 2,
        dimnames = list(year = template_years, age = template_ages)
      ),
      M = matrix(NA_real_, 3, 2,
        dimnames = list(year = template_years, age = template_ages)
      )
    ),
    sdrep = NULL,
    fixed_par = data.frame(
      par = "log_sd_catch", coef = "fishery", est = 1,
      se = 0.1, se_scale = "sd", lwr = 0.8, upr = 1.2
    ),
    random_par = list(log_f = data.frame(
      year = template_years[1:2], age = 1L,
      est = 1:2
    )),
    obs_pred = list(
      catch = data.frame(
        year = template_obs$catch$year, age = template_obs$catch$age,
        fleet = template_obs$catch$fleet, obs = template_obs$catch$obs,
        pred = 1:6, sd = 1, std_res = 0, osa_res = 0
      ),
      index = data.frame(
        year = template_obs$index$year, age = template_obs$index$age,
        survey = template_obs$index$survey, obs = template_obs$index$obs,
        pred = 1:6, sd = 1, std_res = 0, osa_res = 0, q = 1
      )
    ),
    pop = template_pop, is_converged = TRUE, grad_tol = 0.01
  )
  source_outputs <- data.frame(
    assessment_id = "translation_fixture",
    type = c("biomass", "population", "mortality", "mortality"),
    measure = c(
      "SSB", "numbers_at_age", "fishing_mortality_at_age",
      "fishing_mortality_at_age"
    ),
    year = c(2000, 2000, 2000, 2000), age = c(NA, 1, 1, 2), age_group = NA_character_,
    fleet = c(NA_character_, NA_character_, "Residual catch", "Residual catch"),
    survey = c(NA_character_, NA_character_, NA_character_, NA_character_),
    value = c(900, 100, 0.1, 0.2), se = NA_real_, lwr = NA_real_, upr = NA_real_,
    unit = c("t", "fish", "per year", "per year"), source_type = "official_table",
    source_reference = "fixture", notes = NA_character_
  )
  template_reference <- .database_to_tam_ref(
    "translation_fixture", source_outputs,
    obs = template_obs,
    years = template_years, ages = template_ages, terminal_year = 2002,
    comparison_scales = c(ssb = 1e-3), template = template_fit
  )
  expect_equal(names(template_reference), c(
    "dat", "pop", "rep", "obs_pred", "fixed_par", "random_par", "call", "comparison_scales"
  ))
  expect_true(is.null(template_reference$comparisons))
  expect_true(is.null(template_reference$opt))
  expect_true(is.null(template_reference$obj))
  expect_true(is.list(attr(template_reference, "alignment")))
  expect_equal(names(template_reference$pop), names(template_fit$pop))
  expect_equal(names(template_reference$rep), names(template_fit$rep))
  expect_equal(names(template_reference$obs_pred), names(template_fit$obs_pred))
  expect_equal(names(template_reference$random_par), names(template_fit$random_par))
  expect_equal(nrow(template_reference$pop$N), nrow(template_fit$pop$N))
  expect_equal(
    nrow(template_reference$random_par$log_f),
    nrow(template_fit$random_par$log_f)
  )
  expect_equal(
    template_reference$random_par$log_f$year,
    template_fit$random_par$log_f$year
  )
  expect_equal(all(is.na(template_reference$random_par$log_f$est)), TRUE)
  expect_equal(template_reference$pop$N$est[template_reference$pop$N$year == 2000 &
    template_reference$pop$N$age == 1], .1)
  expect_equal(template_reference$pop$F$est[template_reference$pop$F$year == 2000 &
    template_reference$pop$F$age == 1], 0.1)
  expect_equal(template_reference$pop$F$est[template_reference$pop$F$year == 2000 &
    template_reference$pop$F$age == 2], 0.2)
  expect_equal(all(is.na(template_reference$pop$F$est[
    template_reference$pop$F$year != 2000
  ])), TRUE)
  expect_equal(all(is.na(template_reference$pop$N$est[
    !(template_reference$pop$N$year == 2000 & template_reference$pop$N$age == 1)
  ])), TRUE)
  expect_equal(template_reference$pop$M$est, rep(0.2, 6))
  expect_equal(all(is.na(template_reference$rep$S_total)), TRUE)
  expect_equal(attr(template_reference, "native_pop")$ssb$est, 900)
  expect_equal(template_reference$rep$N["2000", "1"], .1)
  expect_equal(template_reference$rep$N["2001", "1"], NA_real_)
  expect_equal(
    template_reference$rep$M[, "2"],
    setNames(rep(0.2, 3), as.character(template_years))
  )
  expect_equal(template_reference$dat$obs, template_obs)
  expect_equal(template_reference$obs_pred$catch$pred, rep(NA_real_, 6))
  expect_equal(template_reference$fixed_par$est, NA_real_)
  expect_equal(template_fit$fixed_par$est, 1)
  expect_equal(template_reference$comparison_scales[["ssb"]], 1e-3)
  expect_equal(template_reference$comparison_scales[["recruitment"]], .001)

  observation_outputs <- data.frame(
    assessment_id = "translation_fixture",
    type = c("catch", "index", "catchability"),
    measure = c("predicted_catch", "predicted_index", "q"),
    year = c(2000, 2001, NA), age = c(1, 2, 2),
    age_group = "", fleet = c("fishery", "", ""),
    survey = c("", "RV", "RV"),
    value = c(20, 25, .2), se = c(NA, NA, .04),
    lwr = c(NA, NA, .16), upr = c(NA, NA, .24),
    unit = c("fish", "index units", "index units per fish"),
    source_type = "native_model", source_reference = "fixture",
    notes = "fixture", stringsAsFactors = FALSE
  )
  observation_template <- template_fit
  observation_template$obs_pred$index$q_se <- NA_real_
  observation_template$obs_pred$index$q_se_scale <- "log"
  observation_template$obs_pred$index$q_lwr <- NA_real_
  observation_template$obs_pred$index$q_upr <- NA_real_
  observation_template$obs_pred$index$q_unit <- NA_character_
  observation_reference <- .database_to_tam_ref(
    "translation_fixture", rbind(source_outputs, observation_outputs),
    obs = template_obs, years = template_years, ages = template_ages,
    terminal_year = 2002, comparison_scales = c(ssb = 1e-3),
    template = observation_template
  )
  expect_equal(
    observation_reference$obs_pred$catch$pred[
      observation_reference$obs_pred$catch$year == 2000 &
        observation_reference$obs_pred$catch$age == 1
    ], 20
  )
  expect_equal(sum(is.finite(observation_reference$obs_pred$catch$pred)), 1L)
  expect_equal(
    observation_reference$obs_pred$index$pred[
      observation_reference$obs_pred$index$year == 2001 &
        observation_reference$obs_pred$index$age == 2
    ], 25
  )
  expect_equal(sum(is.finite(observation_reference$obs_pred$index$pred)), 1L)
  q_rows <- observation_reference$obs_pred$index$age == 2
  expect_equal(observation_reference$obs_pred$index$q[q_rows], rep(.2, 3))
  expect_equal(observation_reference$obs_pred$index$q_se[q_rows], rep(.2, 3))
  expect_equal(observation_reference$obs_pred$index$q_lwr[q_rows], rep(.16, 3))
  expect_equal(observation_reference$obs_pred$index$q_upr[q_rows], rep(.24, 3))
  expect_equal(
    observation_reference$obs_pred$index$q_unit[q_rows],
    rep("index units per fish", 3)
  )
  group_q <- observation_outputs[observation_outputs$measure == "q", , drop = FALSE]
  group_q$age <- 1
  group_q$age_group <- "1-2"
  group_q$value <- .3
  group_q$se <- .06
  group_q$lwr <- .2
  group_q$upr <- .4
  group_q_member <- group_q
  group_q_member$age <- 2
  group_outputs <- rbind(
    source_outputs,
    observation_outputs[observation_outputs$measure != "q", , drop = FALSE],
    group_q,
    group_q_member
  )
  group_reference <- .database_to_tam_ref(
    "translation_fixture", group_outputs,
    obs = template_obs, years = template_years, ages = template_ages,
    terminal_year = 2002, comparison_scales = c(ssb = 1e-3),
    template = observation_template
  )
  expect_equal(group_reference$obs_pred$index$q, rep(.3, 6))
  expect_equal(group_reference$obs_pred$index$q_se, rep(.2, 6))
  expect_equal(group_reference$obs_pred$index$q_lwr, rep(.2, 6))
  expect_equal(group_reference$obs_pred$index$q_upr, rep(.4, 6))
  collapsed_template <- observation_template
  collapsed_template$obs_pred$catch$fleet[] <- NA_character_
  collapsed_reference <- .database_to_tam_ref(
    "translation_fixture", rbind(source_outputs, observation_outputs),
    obs = template_obs, years = template_years, ages = template_ages,
    terminal_year = 2002, comparison_scales = c(ssb = 1e-3),
    template = collapsed_template
  )
  expect_equal(
    collapsed_reference$obs_pred$catch$pred[
      collapsed_reference$obs_pred$catch$year == 2000 &
        collapsed_reference$obs_pred$catch$age == 1
    ], 20
  )
})

test_that("references use pooled observations and the model's last survey year", {
  spec <- list(data = cod_obs, years = 2018:2020, ages = 2:12,
    proj_settings = list(n_proj = 1, n_mean = 2, F_mult = 1))
  template <- .reference_template(spec)
  # The last survey extends one year beyond the source catch series.
  outputs <- data.frame(
    assessment_id = "fixture", year = 2020:2021, age = 2L, age_group = NA_character_,
    type = "population", measure = "numbers_at_age", value = c(123, 456),
    unit = "thousand fish", se = NA_real_, lwr = NA_real_, upr = NA_real_
  )
  ref <- .database_to_tam_ref("fixture", outputs, obs = spec$data,
    terminal_year = 2019L, template = template)
  for (type in c("catch", "index")) {
    raw <- spec$data[[type]]
    expected <- sum(raw$obs[raw$year == 2020 & raw$age >= 12])
    rows <- ref$obs_pred[[type]]
    expect_equal(rows$obs[rows$year == 2020 & rows$age == 12], expected)
    expect_identical(rows$obs, ref$dat$obs[[type]]$obs)
    expect_true(all(is.na(rows$obs[rows$year == 2021])))
  }
  expect_equal(ref$pop$recruitment$est, c(NA, NA, 123, 456))
  expect_equal(ref$pop$N$est[ref$pop$N$age == 2], ref$pop$recruitment$est)
  expect_identical(ref$pop$recruitment$is_proj, c(FALSE, FALSE, FALSE, TRUE))
  expect_true(all(attr(ref, "native_pop")$N$is_proj))
})

test_that("plus groups sum numbers and weight mortality by abundance", {
  years <- 2000:2002
  ages <- 1:2
  obs <- list(
    catch = data.frame(year = 2000, age = 1, fleet = "fishery", obs = 1),
    index = data.frame(year = 2000, age = 1, survey = "RV", obs = 1),
    weight = expand.grid(year = years, age = 1:2),
    maturity = expand.grid(year = years, age = 1:2)
  )
  obs$pop_covariates <- obs$weight[c("year", "age")]
  obs$pop_covariates$M_assumption <- 0.2
  obs$maturity$obs <- 0.5
  output_rows <- function(type, measure, year, age, value, se = NA_real_,
                          lwr = NA_real_, upr = NA_real_) {
    data.frame(
      assessment_id = "plus_group_fixture", type = type, measure = measure,
      year = year, age = age, age_group = ifelse(age >= 2, "2+", NA_character_),
      value = value, se = se, lwr = lwr, upr = upr, unit = "per year",
      source_type = "official_table", source_reference = "fixture",
      notes = "Source table row", stringsAsFactors = FALSE
    )
  }
  outputs <- rbind(
    output_rows("population", "numbers_at_age", 2000, 1:3, c(100, 60, 40)),
    output_rows("mortality", "fishing_mortality_at_age", 2000, 1:3, c(0.1, 0.1, 0.2)),
    output_rows("mortality", "natural_mortality_at_age", 2000, 1:3, c(0.1, 0.3, 0.6)),
    output_rows("mortality", "fishing_mortality_at_age", 2001, 2, 0.3,
      se = 0.03, lwr = 0.2, upr = 0.4
    ),
    output_rows("mortality", "natural_mortality_at_age", 2001, 2, 0.4,
      se = 0.04, lwr = 0.3, upr = 0.5
    )
  )
  outputs$unit[outputs$measure == "numbers_at_age"] <- "fish"
  reference <- .database_to_tam_ref(
    "plus_group_fixture", outputs,
    obs = obs, years = years, ages = ages,
    terminal_year = 2002, age_plus_group = 2L
  )
  plus_n <- reference$pop$N[reference$pop$N$year == 2000 & reference$pop$N$age == 2, ]
  plus_f <- reference$pop$F[reference$pop$F$year == 2000 & reference$pop$F$age == 2, ]
  plus_m <- reference$pop$M[reference$pop$M$year == 2000 & reference$pop$M$age == 2, ]
  terminal_f <- reference$pop$F[reference$pop$F$year == 2001 & reference$pop$F$age == 2, ]
  terminal_m <- reference$pop$M[reference$pop$M$year == 2001 & reference$pop$M$age == 2, ]
  expect_true(nrow(plus_n) == 1L)
  expect_true(plus_n$est == 100)
  expect_true(nrow(plus_f) == 1L)
  expect_equal(plus_f$est, 0.14)
  expect_true(nrow(plus_m) == 1L)
  expect_equal(plus_m$est, 0.42)
  expect_true(is.na(plus_f$se))
  expect_true(is.na(plus_f$lwr))
  expect_true(is.na(plus_f$upr))
  expect_true(is.na(plus_m$se))
  expect_true(is.na(plus_m$lwr))
  expect_true(is.na(plus_m$upr))
  expect_true(nrow(terminal_f) == 1L)
  expect_true(terminal_f$est == 0.3)
  expect_true(terminal_f$se == 0.03)
  expect_true(terminal_f$lwr == 0.2)
  expect_true(terminal_f$upr == 0.4)
  expect_true(nrow(terminal_m) == 1L)
  expect_true(terminal_m$est == 0.4)
  expect_true(terminal_m$se == 0.04)
  expect_true(terminal_m$lwr == 0.3)
  expect_true(terminal_m$upr == 0.5)
  expect_true(grepl("N-weighted", plus_f$notes, fixed = TRUE))
  expect_true(grepl("retained without aggregation", terminal_m$notes, fixed = TRUE))

  # Fixed M on the model grid has one terminal-age row per year and needs no N surface.
  fixed_obs <- obs
  attr(fixed_obs, "translation") <- list(M = list(status = "fixed_numerical_input"))
  fixed_outputs <- output_rows("biomass", "SSB", 2000, NA_real_, 1)
  fixed_outputs$age_group <- NA_character_
  fixed_reference <- .database_to_tam_ref(
    "plus_group_fixture", fixed_outputs,
    obs = fixed_obs, years = years, ages = 1:2,
    terminal_year = 2002, age_plus_group = 2L
  )
  expect_true(nrow(fixed_reference$pop$M) == length(years) * 2L)
  expect_true(all(is.finite(fixed_reference$pop$M$est)))
  expect_true(all(fixed_reference$pop$M$est == 0.2))
})

test_that("source pooling sums counts and fleet F before weighting mortality", {
  n <- expand.grid(year = 2000L, age = 1:2, sex = c("female", "male"), stringsAsFactors = FALSE)
  n$type <- "population"; n$measure <- "numbers_at_age"
  n$value <- c(10, 20, 30, 40); n$unit <- "thousand fish"
  n$fleet <- NA_character_; n$region <- "coast"; n$season <- "annual"
  n$se <- n$lwr <- n$upr <- 1; n$notes <- "Source"
  f <- n; f$type <- "mortality"; f$measure <- "fishing_mortality_at_age"
  f$value <- c(0.1, 0.2, 0.3, 0.4); f$unit <- "per year"; f$fleet <- "fleet1"
  f2 <- f; f2$fleet <- "fleet2"; f2$value <- f$value * 2
  m <- f; m$measure <- "natural_mortality_at_age"; m$fleet <- NA_character_; m$value <- 0.2
  x <- rbind(n, f, f2, m); before <- x
  pooled <- .pool_source_states(x, plus_age = 1L)
  expect_identical(x, before)
  expect_equal(pooled$value[pooled$measure == "numbers_at_age"], 100)
  expect_equal(pooled$value[pooled$measure == "fishing_mortality_at_age"], 0.9)
  expect_equal(pooled$value[pooled$measure == "natural_mortality_at_age"], 0.2)
  expect_true(all(is.na(pooled$se)))
  expect_true(all(is.na(pooled$lwr)))
  expect_true(all(pooled$age == 1))
  mixed <- rbind(x, n[1, ]); mixed$sex[nrow(mixed)] <- "combined"
  expect_error(.pool_source_states(mixed), "Mixed combined")
  expect_error(.pool_source_states(rbind(x, n[1, ])), "unique year-age-sex")
  conflict <- rbind(x, f[1, ]); conflict$fleet[nrow(conflict)] <- NA_character_
  expect_error(.pool_source_states(conflict), "total F or component")
  missing_fleet <- .pool_source_states(x[-which(x$fleet %in% "fleet2")[1], ])
  expect_true(any(is.na(missing_fleet$value[missing_fleet$measure == "fishing_mortality_at_age"])))
  expect_error(.pool_source_states(x[-1, ]), "Both source sexes")
})

test_that("fleet references retain fleet identity and fill only known cells", {
  row <- function(type,measure,age,value,fleet=NA_character_)data.frame(
    assessment_id="fleet_fixture",type=type,measure=measure,year=2000,age=age,
    age_group=NA_character_,value=value,se=NA_real_,lwr=NA_real_,upr=NA_real_,
    unit=if (type == "population") "fish" else "per year",fleet=fleet,source_type="fixture",source_reference="fixture",
    notes="Unchanged source rates")
  outputs <- rbind(row("population","numbers_at_age",1:3,c(100,60,40)),
    row("mortality","fishing_mortality_at_age",1:3,c(.1,.2,.4),"A"),
    row("mortality","fishing_mortality_at_age",1:3,c(.1,.3,.1),"B"))
  reference <- .database_to_tam_ref("fleet_fixture",outputs,years=2000:2001,
    ages=1:2,age_plus_group=2)
  expect_true(is.null(reference$pop$F))
  expect_true(nrow(reference$pop$F_fleet) == 8L)
  d <- reference$pop$F_fleet
  expect_equal(d$est[d$year == 2000 & d$age == 2 & d$fleet == "A"],.28)
  expect_equal(d$est[d$year == 2000 & d$age == 2 & d$fleet == "B"],.22)
  expect_true(all(is.na(d$est[d$year == 2001])))
  array <- array(NA_real_,dim=c(2,2,2),dimnames=list(year=2000:2001,age=1:2,fleet=c("A","B")))
  filled <- .fill_tam_report_array(array,d,2000:2001,1:2)
  expect_equal(filled["2000","2","A"],.28)
  expect_equal(filled["2000","2","B"],.22)
  expect_true(all(is.na(filled["2001",,])))
  shuffled <- .fill_tam_report_array(array,d[rev(seq_len(nrow(d))),],2000:2001,1:2)
  expect_identical(filled,shuffled)
  years <- 2000:2001; ages <- 1:2
  template <- list(dat=list(years=years,ages=ages,
    has_fleet=TRUE,fleets=c("A","C")),pop=list(),rep=list(),obs_pred=list(),
    fixed_par=data.frame(),random_par=list())
  error <- tryCatch(.database_to_tam_ref("fleet_fixture",outputs,years=years,ages=ages,
    template=template),error=function(e)e)
  expect_true(inherits(error,"error"))
  expect_true(grepl("Source F fleet names",conditionMessage(error),fixed=TRUE))
})

test_that("inferred count units retain their provenance and plotting labels", {
  units <- c("thousand fish (inferred; Table 4.6.14 labels units NA)",
    "thousand fish; inferred from Table 4.6.14","million fish (inferred from source)",
    "fish per tow","native survey index units (unit unresolved)",
    "fish per tow (inferred from source)","unresolved (inferred from source)")
  data <- data.frame(year=2000,age=seq_along(units),est=seq_along(units),
    se=.1,lwr=.5,upr=10,unit=units,notes="Original source note")
  before <- data
  clean <- .reference_count_units(data)
  expect_identical(data,before)
  expect_identical(clean$unit[1:3],c("thousand fish","thousand fish","million fish"))
  expect_identical(clean$unit[4:7],units[4:7])
  expect_identical(clean[setdiff(names(clean),c("unit","notes"))],data[setdiff(names(data),c("unit","notes"))])
  expect_identical(.reference_count_units(clean),clean)
  for(i in 1:3)expect_true(grepl(units[i],clean$notes[i],fixed=TRUE))
  expect_identical(.unit_label(clean[1:2,],"Abundance"),"Abundance (thousand fish)")
  error <- tryCatch(.unit_label(clean[1:3,],"Abundance"),error=function(e)e)
  expect_true(inherits(error,"error"))
  expect_true(grepl("incompatible units",conditionMessage(error),fixed=TRUE))
  outputs <- transform(data[1:2,],assessment_id="inferred_fixture",type="population",measure="numbers_at_age",
    age_group=NA_character_,value=est,source_type="source_table",source_reference="Table 4.6.14")
  reference <- .database_to_tam_ref("inferred_fixture",outputs,years=2000:2001,ages=1:2)
  expect_identical(outputs$unit,units[1:2])
  expect_true(all(reference$pop$N$unit[reference$pop$N$year == 2000] == "thousand fish"))
  patterns <- .tidy_patterns(reference$pop,reference=TRUE,target_units=list(numbers="thousand fish"))$population
  expect_true(sum(is.finite(patterns$est)) == 2L)
  widget <- plot_matrix(patterns,metric=~metric)
  spec <- widget$jsHooks$render[[1L]]$data
  expect_identical(spec$metrics[[1L]]$unit,"thousand fish")
  expect_true(any(grepl("Table 4.6.14",unlist(spec$metrics[[1L]]$cells[[1L]]$text),fixed=TRUE)))
})

test_that("estimated mortality is never reported as a measured source surface", {
  output <- data.frame(assessment_id = "fixture", year = 2018L, age = NA_integer_,
    type = "biomass", measure = "SSB", age_group = "", value = 24, unit = "tonnes",
    se = NA_real_, lwr = NA_real_, upr = NA_real_)
  obs <- list(pop_covariates = data.frame(year = output$year, age = 2L, M_assumption = 0.3))
  obs$weight <- obs$pop_covariates[c("year", "age")]
  for (status in c("estimated_in_source", "no_numerical_input")) {
    attr(obs, "translation") <- list(M = list(status = status))
    ref <- .database_to_tam_ref("fixture", output, obs = obs)
    expect_true(is.null(ref$pop$M))
  }
  attr(obs, "translation") <- list(M = list(status = "fixed_numerical_input"))
  ref <- .database_to_tam_ref("fixture", output, obs = obs)
  expect_true(ref$pop$M$est == 0.3)
})

test_that("report conversions preserve log SEs and scale natural intervals", {
  x <- data.frame(est = 2000, lwr = 1000, upr = 3000, se = .2,
    se_scale = "log", unit = "fish")
  y <- .convert_report_units(x, "thousand fish", "numbers")
  expect_equal(y$est, 2)
  expect_equal(y$lwr, 1)
  expect_equal(y$upr, 3)
  expect_equal(y$se, .2)
  x$se <- 100
  x$se_scale <- "reported"
  expect_equal(.convert_report_units(x, "thousand fish", "numbers")$se, .1)
})
