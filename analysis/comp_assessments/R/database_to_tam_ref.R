# Low-level source checks can supply partial SAIO tables and artificial
# reporting grids. The shared implementation lives in tinyAM.
database_to_tam_ref <- function(...) tinyAM:::.database_to_tam_ref(...)
.fill_tam_report_array <- function(...) tinyAM:::.fill_tam_report_array(...)
.reference_count_units <- function(...) tinyAM:::.reference_count_units(...)
