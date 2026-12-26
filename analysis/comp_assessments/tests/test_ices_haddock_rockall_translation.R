source("analysis/comp_assessments/R/run_assessment.R")
source("analysis/comp_assessments/tests/helper_stock.R")

record <- read_assessment("ices_haddock_rockall_2026", read_database())
original <- record
stock <- .test_stock(record)
obs <- stock$obs
dat <- stock$dat
par <- tinyAM::make_par(dat)
index <- obs$index
q3 <- index$survey == "Modelled Q3"
provenance <- attr(obs, "translation")$source_provenance

# The 2026 TAF data_stockweights.R copies the catch weights to stock weights.
weights <- subset(record$inputs, type == "weight" & measure == "weight_at_age")
catch_weights <- subset(record$inputs, type == "catch_weight" & measure == "weight_at_age")
key <- function(x) paste(x$year, x$age)
stopifnot(
  identical(record, original), is.null(stock$fit),
  inherits(stock$spec, "tam_translation"), is.null(stock$spec$start_par),
  identical(stock$years, 1991:2025), identical(stock$ages, 1:8),
  stock$age_plus_group == 8L, identical(stock$comparison_aggregates, "ssb"),
  nrow(obs$catch) == 280L, nrow(obs$weight) == 280L, nrow(obs$maturity) == 280L,
  all(obs$pop_covariates$M_assumption > 0),
  nrow(weights) == 280L, nrow(catch_weights) == 280L,
  all(obs$weight$obs == weights$value[match(key(obs$weight), key(weights))]),
  all(obs$weight$obs == catch_weights$value[match(key(obs$weight), key(catch_weights))]),
  any(provenance$component == "weight" &
      provenance$source_type == "reconstructed_source_input" &
      grepl("data_stockweights.R", provenance$source_reference, fixed = TRUE))
)

# The five CV replacements in 2026 TAF data.R affect only the Modelled Q3 series.
cv <- subset(record$inputs, type == "index" & survey == "Modelled Q3" &
  measure == "relative_standard_error")
edited <- key(cv) %in% c("2023 1", "2024 2", "2025 3", "2024 1", "2025 2")
cv$value[edited] <- ave(cv$value, cv$age, FUN = max)[edited]
expected <- cv$value[match(key(index[q3, ]), key(cv))]
stopifnot(
  nrow(index) == 247L, sum(index$survey == "Rockall pt1") == 55L, sum(q3) == 192L,
  nrow(cv) == 192L, sum(edited) == 5L, !anyNA(expected),
  all(index$relative_sd[!q3] == 1),
  isTRUE(all.equal(index$relative_sd[q3], sqrt(log1p(expected^2)))),
  isTRUE(all.equal(as.numeric(dat$log_sd_index_supplied), log(dat$obs$index$relative_sd)))
)

# Test the recipe itself against the 2026 TAF state, q and variance keys.
stopifnot(
  dat$N_settings$process == "iid", dat$N_settings$init == "latent",
  dat$R_settings$process == "rw", dat$R_settings$init == "latent",
  ncol(dat$process_sd$N$matrix) == 1L,
  dat$F_settings$process == "cor_rw", identical(dat$F_settings$mean_ages, 2:5),
  identical(as.character(dat$F_settings$age_blocks), c(as.character(1:5), rep("6-8", 3))),
  identical(dim(par$log_f), c(35L, 6L)),
  ncol(dat$sd_catch_modmat) == 2L,
  all(dat$sd_catch_modmat[, 2] == (dat$obs$catch$year >= 2011)),
  length(par$log_q) == 8L, length(par$log_sd_index) == 2L,
  all(as.character(index$q_key) == paste(index$survey,
    ifelse(index$age >= 4, "4-8", index$age), sep = ".")),
  setequal(names(par$log_q_power), c("age1", "ages2_8")),
  all(is.na(index$q_power_group[!q3])),
  all(index$q_power_group[q3] == ifelse(index$age[q3] == 1, "age1", "ages2_8"))
)
cat("Rockall haddock preparation, weight provenance and TAF settings passed.\n")
