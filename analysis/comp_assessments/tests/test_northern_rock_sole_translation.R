source("analysis/comp_assessments/R/run_assessment.R")
source("analysis/comp_assessments/tests/helper_stock.R")
x <- read_assessment("afsc_northern_rock_sole_ebs_2024")
original <- x
s <- .test_stock(x)
stopifnot(identical(x,original),is.null(s$fit),identical(s$years,1982:2023),
  identical(s$ages,5:20),!"start_par" %in% names(s$fit_call),
  all(s$obs$maturity$spawn_time==1/12),all(s$obs$index$samp_time==.5),
  all(s$observations$sex=="female"),all(s$comparison_outputs$sex=="female"),
  all(is.finite(s$obs$index$log_sd)),all(s$obs$index$log_sd>0),
  identical(s$settings$N_settings$init, "free"),
  identical(s$settings$R_settings$sd, 0.6),
  identical(s$settings$F_settings$age_breaks, c(5:17, 21)),
  all(abs(s$dat$log_mu_supplied_m - log(0.15)) < 1e-12),
  ncol(s$dat$M_modmat) == 0L, length(s$dat$M_terms) == 1L,
  length(s$dat$M_terms[[1L]]$groups) == 1L, s$dat$M_terms[[1L]]$sd == 0.2,
  is.null(s$dat$M_terms[[1L]]$sd_parameter),
  ncol(s$dat$sd_index_modmat) == 1L, all(s$dat$sd_index_modmat == 1),
  s$comparison_definitions$F_bar$status=="approximate")
ref <- database_to_tam_ref(x$assessment$assessment_id,s$comparison_outputs,
  obs=s$obs,years=s$years,ages=s$ages,age_plus_group=20,assumptions=x$assumptions,
  comparison_definitions=s$comparison_definitions)
stopifnot(nrow(ref$pop$recruitment)==42,all(ref$pop$recruitment$unit=="million fish"),
  all(ref$pop$N$sex=="female"),all(ref$pop$M$est==.192),all(ref$pop$M$se==.003))
cat("Northern rock sole female observations, estimated M, units, timing and fit-disabled preparation passed.\n")
