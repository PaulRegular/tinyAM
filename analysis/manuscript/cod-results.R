# From analysis/manuscript, source("cod-results.R") after rerunning the case study.
# The manuscript reads only the cod-summary chunk and the saved comparison.

## ---- cod-refresh
library(tinyAM)
models <- readRDS("../case_study/outputs/models.rds")
hind <- readRDS("../case_study/outputs/hindcasts.rds")
stopifnot(identical(names(models), c("scaa", "sam", "ncam")))
scaa <- models$scaa
sam <- models$sam
ncam <- models$ncam

## Residuals in the age and year window discussed in the text ----
resid_years <- 1995:2003
resid_ages <- 6:8
res <- lapply(models, residuals, type = "quantile")
rv <- lapply(res, function(d) {
  subset(d, type == "index" & survey == "Fall 2J3KL" & is.finite(residual) &
           year %in% resid_years & age %in% resid_ages)
})
negative_residuals <- vapply(rv, function(x) {
  stopifnot(identical(x[c("year", "age")], rv$scaa[c("year", "age")]))
  sum(x$residual < 0)
}, integer(1))

## Table 1 and forecast skill ----
# Use the shared peels and observations from the printed hindcast summary.
hc <- tinyAM:::.retro_summary(hind)
aic <- AIC(scaa, sam, ncam)
caic <- cAIC(scaa, sam, ncam)
comparison <- merge(hc$rho, hc$table, by = "model", sort = FALSE)
stopifnot(setequal(comparison$model, names(models)), !anyDuplicated(comparison$model))
comparison <- comparison[match(names(models), comparison$model), ]
comparison$AIC <- aic[comparison$model, "AIC"]
comparison$cAIC <- caic[comparison$model, "cAIC"]
comparison$model <- toupper(comparison$model)

## Survey catchability and terminal spawning stock biomass ----
# The monotone curve can reach its plateau before the final age block.
cod_plateau <- vapply(models, function(fit) {
  index <- fit$obs_pred$index
  q <- max(index$q)
  age <- min(index$age[index$q == q])
  stopifnot(all(index$q[index$age >= age] == q))
  c(age = age, q = q)
}, numeric(2))
cod_ssb <- subset(get_ssb(models), year == max(scaa$dat$years) & !is_proj)
stopifnot(identical(as.character(cod_ssb$model), names(models)), all(cod_ssb$unit == "tonnes"))

## Save one row per model, retaining unrounded estimates ----
cod <- data.frame(
  comparison[c("model", "AIC", "cAIC", "rho_ssb", "rho_recruitment", "rho_F_bar", "RMSE", "MASE")],
  q_age = cod_plateau["age", ], q = cod_plateau["q", ], ssb_tonnes = cod_ssb$est,
  negative_residuals, n_indices = nrow(rv$scaa),
  residual_seed = vapply(res, attr, integer(1), which = "residual_seed"),
  first_year = min(scaa$dat$years), last_year = max(scaa$dat$years),
  first_age = min(scaa$dat$ages), last_age = max(scaa$dat$ages),
  resid_first_year = min(resid_years), resid_last_year = max(resid_years),
  resid_first_age = min(resid_ages), resid_last_age = max(resid_ages),
  requested_peels = hc$requested_peels, common_peels = hc$common_peels, scored_peels = hc$scored_peels
)
write.csv(cod, "cod-results.csv", row.names = FALSE)

## ---- cod-summary
comparison <- read.csv("cod-results.csv")
hc <- unique(comparison[c(
  "first_year", "last_year", "first_age", "last_age", "resid_first_year", "resid_last_year",
  "resid_first_age", "resid_last_age", "n_indices", "residual_seed", "q_age",
  "requested_peels", "common_peels", "scored_peels"
)])
stopifnot(identical(comparison$model, c("SCAA", "SAM", "NCAM")), nrow(hc) == 1L,
          all(is.finite(as.matrix(comparison[-1]))))
cod_years <- c(hc$first_year, hc$last_year)
cod_ages <- c(hc$first_age, hc$last_age)
resid_years <- hc$resid_first_year:hc$resid_last_year
resid_ages <- hc$resid_first_age:hc$resid_last_age
n_indices <- hc$n_indices
cod_seed <- hc$residual_seed
negative_residuals <- setNames(comparison$negative_residuals, tolower(comparison$model))
cod_q_age <- hc$q_age
cod_q_text <- knitr::combine_words(sprintf("%.2f", comparison$q), oxford_comma = FALSE)
cod_ssb_kt <- setNames(comparison$ssb_tonnes / 1000, comparison$model)
cod_ssb_text <- knitr::combine_words(round(cod_ssb_kt), oxford_comma = FALSE)
cod_mase <- comparison$MASE[comparison$model == "NCAM"]
cod_reduction <- round(100 * (1 - cod_mase))

# Flag changes that would require revisiting the interpretation in the text.
rho <- comparison[c("rho_ssb", "rho_recruitment", "rho_F_bar")]
stopifnot(
  n_indices > 0, all(negative_residuals[c("scaa", "sam")] == n_indices),
  with(comparison, AIC[model == "NCAM"] < AIC[model == "SCAA"]),
  with(comparison, model[which.min(cAIC)] == "SAM"),
  all(vapply(rho, function(x) comparison$model[which.min(abs(x))] == "SCAA", logical(1))),
  with(comparison, model[which.min(RMSE)] == "NCAM" && model[which.max(RMSE)] == "SCAA"),
  with(comparison, model[which.max(MASE)] == "SCAA" && identical(model[MASE < 1], "NCAM"))
)
