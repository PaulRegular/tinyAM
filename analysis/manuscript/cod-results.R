# Northern cod results from the saved fits and hindcasts in case-study-source.
stopifnot(identical(names(models), c("scaa", "sam", "ncam")))
cod_years <- range(scaa$dat$years)
cod_ages <- range(scaa$dat$ages)

## Residuals in the age and year window discussed in the text ----
resid_years <- 1995:2003
resid_ages <- 6:8
rv <- lapply(models, function(fit) {
  d <- residuals(fit, type = "quantile")
  subset(d, type == "index" & survey == "Fall 2J3KL" & is.finite(residual) &
           year %in% resid_years & age %in% resid_ages)
})
n_indices <- nrow(rv$scaa)
negative_residuals <- vapply(rv, function(x) {
  stopifnot(identical(x[c("year", "age")], rv$scaa[c("year", "age")]))
  sum(x$residual < 0)
}, integer(1))
stopifnot(n_indices > 0, all(negative_residuals[c("scaa", "sam")] == n_indices))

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

cod_mase <- comparison$MASE[comparison$model == "NCAM"]
cod_reduction <- round(100 * (1 - cod_mase))

# Flag changes that would require revisiting the interpretation in the text.
rho <- comparison[c("rho_ssb", "rho_recruitment", "rho_F_bar")]
stopifnot(
  with(comparison, AIC[model == "NCAM"] < AIC[model == "SCAA"]),
  with(comparison, model[which.min(cAIC)] == "SAM"),
  all(vapply(rho, function(x) comparison$model[which.min(abs(x))] == "SCAA", logical(1))),
  with(comparison, model[which.min(RMSE)] == "NCAM" && model[which.max(RMSE)] == "SCAA"),
  with(comparison, model[which.max(MASE)] == "SCAA" && identical(model[MASE < 1], "NCAM"))
)

## Survey catchability ----
# The monotone curve can reach its plateau before the final age block.
cod_plateau <- vapply(models, function(fit) {
  index <- fit$obs_pred$index
  q <- max(index$q)
  age <- min(index$age[index$q == q])
  stopifnot(all(index$q[index$age >= age] == q))
  c(age = age, q = q)
}, numeric(2))
cod_q_age <- unique(cod_plateau["age", ])
stopifnot(length(cod_q_age) == 1L)
cod_q_text <- knitr::combine_words(sprintf("%.2f", cod_plateau["q", ]), oxford_comma = FALSE)

## Terminal spawning stock biomass ----
cod_ssb <- subset(get_ssb(models), year == cod_years[2] & !is_proj)
stopifnot(identical(as.character(cod_ssb$model), names(models)), all(cod_ssb$unit == "tonnes"))
cod_ssb_text <- knitr::combine_words(round(cod_ssb$est / 1000), oxford_comma = FALSE)
