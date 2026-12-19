## Source readiness ----
background <- c(
  "### British Columbia petrale sole, 2024 assessment", "",
  print_sources(source$assessment), "",
  "The coastwide Stock Synthesis assessment combines three fixed-M models. The final catch year is 2023 and the January 2024 biomass is a boundary estimate.",
  "The base-M supplement provides catches, survey indices, joint-sex age compositions and biological settings. The public female SSB posterior subset and the published ensemble summaries represent different sources of uncertainty.",
  "The pooled age-based approximation remains sensitive to the plus age and fit period. Catch-at-age observations overlap only part of the survey series. The comparison is on hold pending a defensible treatment of unsampled years and the sex-specific age data."
)
cli::cli_abort(c(
  "BC petrale comparison is on hold pending a stable translation of the base-M assessment.",
  "i" = "Review the joint-sex age compositions and coverage of catch and survey years before fitting.",
  "i" = "See the SAIO source review for dfo_petrale_bc_2024."
))
