x <- read_assessment("afsc_cod_ebs_2024", database)
original <- x
s <- .prepare_stock(x)
recipe <- tinyAM:::.load_translation(.assessment_translation(x$assessment$assessment_id))
key <- recipe$.ebs_cod_age_key(x$inputs)
lengths <- as.numeric(rownames(key))
stopifnot(identical(x,original),is.null(s$fit),identical(s$spec$years,2000:2023),
  identical(s$spec$ages,1:12),!"start_par" %in% names(s$spec),
  all(s$obs$index$samp_time==.5),all(s$obs$maturity$spawn_time==0),
  all(s$obs$pop_covariates$M_assumption==.3866),
  is.null(s$spec$R_settings$sd),
  identical(s$spec$R_settings$process,"iid"),all(is.finite(s$obs$weight$obs)),
  all(s$obs$weight$obs>0),all(s$obs$maturity$obs>=0 & s$obs$maturity$obs<=.5),
  all(abs(rowSums(key)-1)<1e-12))
raw <- x$inputs
total <- raw[raw$measure=="total_numbers",]
active <- raw[raw$type=="index" & raw$measure=="proportion_at_age" & grepl("^Active",raw$notes),]
for(year in setdiff(2000:2023,2020)) {
  p <- active[active$year==year,]; p$value <- p$value/sum(p$value)
  survey <- s$obs$index[s$obs$index$year == year, ]
  expected <- p$value[match(survey$age, p$age)] * total$value[total$year == year]
  got <- survey$obs
  stopifnot(setequal(survey$age, s$spec$ages), all(survey$unit == "thousand fish"))
  stopifnot(max(abs(got-expected))<1e-7)
}
stopifnot(all(is.na(s$obs$index$obs[s$obs$index$year==2020])))
length_rows <- raw[raw$type=="catch" & raw$measure=="proportion_at_length" & raw$year %in% s$spec$years,]
coverage <- vapply(split(length_rows,length_rows$year),function(z)
  sum(z$value[z$length_bin %in% lengths])/sum(z$value),numeric(1))
stopifnot(min(coverage)>.994,all(coverage<1),
  all(s$comparison$comparison_definitions$F$status=="approximate"),
  s$comparison$comparison_definitions$ssb$status=="approximate")
stopifnot(s$dat$F_settings$process == "cor_rw")
# The reviewed shared-level alternative must not add free projection means.
candidate_obs <- s$obs
candidate_obs$catch$F_year <- factor(candidate_obs$catch$year)
candidate_settings <- s$spec[endsWith(names(s$spec), "_settings")]
candidate_settings$F_settings <- list(process="iid",mu_form=~F_year+factor(age))
candidate <- do.call(tinyAM::prepare_tam,c(
  list(data=candidate_obs,years=s$spec$years,ages=s$spec$ages),candidate_settings))
stopifnot(ncol(candidate$F_modmat) == length(s$spec$years) + length(s$spec$ages) - 1L,
  qr(candidate$F_modmat)$rank == ncol(candidate$F_modmat))
candidate_settings$proj_settings <- list(n_proj = 2)
projected <- do.call(tinyAM::prepare_tam,c(
  list(data=candidate_obs,years=s$spec$years,ages=s$spec$ages),candidate_settings))
stopifnot(ncol(projected$F_modmat) == ncol(candidate$F_modmat))
for(age in s$spec$ages) {
  rows <- projected$pop_data$age == age & projected$pop_data$year >= max(s$spec$years)
  stopifnot(all(apply(projected$F_modmat[rows,,drop=FALSE],2,function(x)length(unique(x))) == 1L))
}
ref <- tinyAM:::.database_to_tam_ref(x$assessment$assessment_id,s$comparison$comparison_outputs,
  obs=s$obs,years=s$spec$years,ages=s$spec$ages,age_plus_group=12,assumptions=x$assumptions,
  comparison_definitions=s$comparison$comparison_definitions)
stopifnot(all(is.finite(ref$pop$N$est)),all(is.finite(ref$pop$F$est)))
cat("EBS cod empirical age allocation, omitted length mass, number-index scaling, fixed M, proxy biology and disabled-fit preparation passed.\n")
