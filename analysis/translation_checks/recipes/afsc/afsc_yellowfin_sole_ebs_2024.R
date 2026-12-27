x <- read_assessment("afsc_yellowfin_sole_ebs_2024", database)
original <- x
s <- .prepare_stock(x)
.test_female_shares(x$inputs, s$obs)
stopifnot(identical(x,original),is.null(s$fit),identical(s$spec$years,1975:2023),
  identical(s$spec$ages,1:20),!"start_par" %in% names(s$spec),
  all(s$obs$maturity$spawn_time==4/12),all(s$obs$index$samp_time==.5),
  all(s$obs$pop_covariates$M_assumption==.12),
  identical(s$spec$F_settings$age_breaks, c(1:17, 21)),
  identical(s$spec$F_settings$mean_ages, 2:20),
  identical(s$spec$N_settings$init, "free"),
  identical(s$obs$catch$sel_age, pmin(s$obs$catch$age, 17)),
  identical(s$obs$index$q_age, pmin(s$obs$index$age, 17)),
  all(as.integer(s$obs$catch$era) == findInterval(s$obs$catch$year, c(1975,1985,1990,2008))),
  all(as.integer(s$obs$catch$band) == findInterval(s$obs$catch$age, c(1,7,17))),
  identical(s$spec$catch_settings$cor_str, "ar1"),
  ncol(s$dat$sd_catch_modmat) == 3L, ncol(s$dat$sd_index_modmat) == 20L,
  identical(s$comparison$comparison_definitions$recruitment$ages, 2L),
  identical(s$comparison$comparison_definitions$abundance$ages, 2:20),
  identical(s$comparison$comparison_definitions$ssb$ages, 2:20),
  setequal(s$comparison$comparison_outputs$year, 1982:2023),
  all(is.finite(as.matrix(s$obs$index[c("temperature","start_date","interaction","log_sd")]))),
  all(s$comparison$comparison_outputs$sex=="female"),
  !any(s$comparison$comparison_outputs$measure=="natural_mortality_at_age"))
print_error <- function(x) .5*10^(floor(log10(pmax(abs(x),1e-300)))-5)
for(year in 1982:2023) {
  z <- s$comparison$comparison_outputs[s$comparison$comparison_outputs$measure=="mature_biomass_at_age" &
    s$comparison$comparison_outputs$year==year,]
  native <- x$outputs[x$outputs$measure=="SSB" & x$outputs$year==year,]
  nn <- x$outputs[x$outputs$measure=="numbers_at_age" & x$outputs$sex=="female" & x$outputs$year==year,]
  ff <- x$outputs[x$outputs$measure=="fishing_mortality_at_age" & x$outputs$sex=="female" & x$outputs$year==year,]
  coef <- z$value/nn$value
  bound <- 1000*print_error(native$value) +
    sum(coef*((nn$value+print_error(nn$value))*exp(print_error(ff$value)*4/12)-nn$value))
  stopifnot(abs(sum(z$value)-native$value*1000)<=bound+1e-4)
}
ref <- tinyAM:::.database_to_tam_ref(x$assessment$assessment_id,s$comparison$comparison_outputs,
  obs=s$obs,years=s$spec$years,ages=s$spec$ages,age_plus_group=20,assumptions=x$assumptions,
  comparison_definitions=s$comparison$comparison_definitions)
# The model recruits at age 1. The paper compares female entry at age 2.
rec <- ref$pop$recruitment
stopifnot(identical(rec$year,1975:2023), all(rec$age == 1),
  all(is.finite(rec$est) == (rec$year >= 1982)),
  all(rec$unit[rec$year >= 1982] == "billion fish"),
  all(ref$pop$N$sex[ref$pop$N$year >= 1982] == "female"))
cat("Yellowfin sole female conversion, timing, fixed M, SSB identity and fit-disabled preparation passed.\n")
