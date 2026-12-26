source("analysis/comp_assessments/tests/helper_stock.R")

source_record <- read_assessment("ices_plaice_irish_sea_7a_2026")
translated <- .test_stock(source_record)

stopifnot(
  identical(translated$years, 1981:2025),
  identical(translated$ages, 1:8),
  identical(translated$age_plus_group, 8L),
  nrow(translated$obs$catch) == 360L,
  sum(is.na(translated$obs$catch$obs)) == 2L,
  all(translated$obs$catch$unit == "thousand fish"),
  nrow(translated$obs$index) == 224L,
  identical(unique(translated$obs$index$survey), "UK BTS-Q3"),
  identical(unique(translated$obs$index$samp_time), 0.8),
  length(unique(translated$obs$index$q_key)) == 7L,
  identical(translated$spec$N_settings$process, "iid"),
  identical(translated$spec$N_settings$init, "latent"),
  identical(translated$spec$R_settings$init, "latent"),
  identical(translated$spec$R_settings$process, "rw"),
  identical(translated$spec$F_settings$process, "cor_rw"),
  identical(as.character(translated$dat$F_settings$age_blocks),
    c(as.character(1:6), "7-8", "7-8")),
  identical(translated$spec$M_settings$process, "off"),
  identical(paste(deparse(translated$spec$index_settings$q_form), collapse = ""), "~0 + q_key"),
  translated$comparison_definitions$F_bar$status == "matched",
  translated$comparison_definitions$ssb$status == "matched",
  inherits(translated$spec, "tam_translation"),
  is.null(attr(translated$spec, "warm_start"))
)

cat("Irish Sea plaice translation prepares with the missing catch cells and the documented model settings.\n")
