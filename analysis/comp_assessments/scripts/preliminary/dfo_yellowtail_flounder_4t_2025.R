fit_stage <- "source_readiness"
background <- c(
  "### Southern Gulf of St. Lawrence yellowtail flounder: numeric inputs are unavailable", "",
  print_sources(source$assessment), "",
  "The official summary identifies age-based assessment inputs, but numeric catch, survey and biological age schedules have not been recovered from the detailed assessment source.",
  "Figure 1 supplies digitized biomass at ages 5+ for 1985–2024 and mean M over all ages for 1985–2025. DFO reports the 2025 biomass of 8,269 t directly. These aggregate outputs cannot supply spawning biomass, mortality by age or the missing observations.",
  "No fit or source-based starting values are attempted."
)
cli::cli_abort(c(
  "Yellowtail flounder lacks numeric age inputs and biology for fitting.",
  "x" = "Summary descriptions and age-5+ biomass do not provide the required observation arrays or SSB.",
  "i" = "Reopen this recipe if the detailed report or source data become accessible."
))
