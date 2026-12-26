pkgload::load_all(".", quiet = TRUE, helpers = FALSE)
if (!exists(".assessment_stock", mode = "function")) {
  source("analysis/comp_assessments/R/run_assessment.R")
}

# Check the modeled age distribution against the female component of joint-sex samples.
.test_female_shares <- function(inputs, data) {
  for (stream in c("catch", "index")) {
    obs <- data[[stream]]
    obs <- obs[is.finite(obs$obs), ]
    p <- subset(inputs, type == stream & measure == "proportion_at_age" & sex == "female")
    expected <- p$value[match(paste(obs$year, obs$age), paste(p$year, p$age))]
    shares <- function(x) x / ave(x, obs$year, FUN = sum)
    stopifnot(nrow(obs) > 0, !anyNA(expected), isTRUE(all.equal(shares(obs$obs), shares(expected))))
  }
}

.test_stock <- function(source_record, ...) {
  stock <- .assessment_stock(source_record, do_fit = FALSE, silent = TRUE, ...)
  if (inherits(stock$error, "error")) stop(stock$error)
  out <- as.list(stock$env)
  args <- out$spec[intersect(names(out$spec), names(formals(tinyAM::prepare_tam)))]
  out$dat <- do.call(tinyAM::prepare_tam, args)
  out$settings <- out$spec[endsWith(names(out$spec), "_settings")]
  out
}
