# Compare all available recipes to the study runner, without fitting.
entries <- subset(tinyAM::list_translations(), !blocked)
missing <- setdiff(entries$assessment_id, database$assessments$assessment_id)
# The Argentine hake recipe has its own synthetic test in tests/testthat.
stopifnot(all(missing %in% "argentina_merluccius_hubbsi_south_41s_2025"))
entries <- subset(entries, !assessment_id %in% missing)
for (i in seq_len(nrow(entries))) {
  id <- entries$assessment_id[i]
  tier <- entries$tier[i]
  record <- read_assessment(id, database)
  original <- record
  prepared <- .prepare_stock(record)
  spec <- tinyAM::translate_assessment(id, database = record, tier = tier)
  stopifnot(identical(record, original), is.null(prepared$fit),
    prepared$translation_tier == tier, inherits(spec, "tam_translation"),
    identical(prepared$spec$years, spec$years), identical(prepared$spec$ages, spec$ages),
    isTRUE(tinyAM::check_tam_data(prepared$obs, quiet = TRUE)),
    isTRUE(all.equal(prepared$obs, spec$data, check.environment = FALSE, tolerance = 0)))
}
message(nrow(entries), " translations agree with the public interface.")
