# Run from the repository root with the manuscript release of SAIO.
pkgload::load_all(".", quiet = TRUE, helpers = FALSE, export_all = FALSE)
source("analysis/comp_assessments/R/run_assessments.R")
database <- read_database(release = "saio-2026-12-23-digitization")

# Use the same recipe as the paper. Build the design matrices without fitting.
.prepare_stock <- function(record, ...) {
  stock <- .assessment_stock(record, do_fit = FALSE, silent = TRUE, ...)
  if (!is.null(stock$error)) stop(stock$error)
  args <- stock$spec[intersect(names(stock$spec), names(formals(tinyAM::prepare_tam)))]
  stock$dat <- do.call(tinyAM::prepare_tam, args)
  stock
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
