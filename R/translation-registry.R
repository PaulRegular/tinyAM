# Shared by the installed package and the comparison scripts in the source tree.
.read_translation_registry <- function(path, tier = NULL) {
  registry <- utils::read.csv(path, stringsAsFactors = FALSE, fileEncoding = "UTF-8")
  tiers <- c("curated", "preliminary")
  if (anyNA(registry$assessment_id) || any(!nzchar(registry$assessment_id)) ||
      anyDuplicated(registry$assessment_id)) {
    cli::cli_abort("Each assessment ID must appear exactly once across both tiers.")
  }
  if (any(!registry$tier %in% tiers) ||
      any(!registry$status %in% c("available", "script", "blocked")) ||
      !is.logical(registry$plus_group) || anyNA(registry$plus_group[registry$status == "available"])) {
    cli::cli_abort("Check the review tier, status and plus group in the translation registry.")
  }
  if (!is.null(tier)) {
    tier <- match.arg(tier, tiers)
    registry <- registry[registry$tier == tier, , drop = FALSE]
  }
  registry
}

# SAIO stores bins that may contain numbers or labels across stocks. Restore
# the stock's own column types after selecting its rows.
.translation_inputs <- function(inputs) {
  bins <- intersect(c("length_bin", "weight_bin"), names(inputs))
  inputs[bins] <- lapply(inputs[bins], utils::type.convert, as.is = TRUE)
  age <- inputs$age
  if (is.double(age) && all(is.na(age) | age == trunc(age))) inputs$age <- as.integer(age)
  inputs
}
