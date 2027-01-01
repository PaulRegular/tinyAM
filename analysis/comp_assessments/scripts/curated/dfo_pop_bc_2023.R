## Source readiness ----
background <- c(
  "### British Columbia Pacific ocean perch, official 2023 assessment", "",
  print_sources(source$assessment), "",
  "DFO Figures F.30 and F.31 show coastwide spawning estimates and age-0 recruitment for both sexes. SAIO flags readings from the graphs. Recruitment medians overlap in 1972–1975.",
  "The trial model represents females aged 5–60+. Age-0 recruitment cannot supply age-5 female abundance. The report labels spawning biomass in tonnes, but the SS3 control distinguishes mature biomass and reproductive output. The final posterior files are needed to confirm the quantity plotted."
)
cli::cli_abort(c(
  "BC Pacific ocean perch comparison is blocked. The definition of spawning output is unresolved.",
  "i" = "No equivalent age-5 female recruitment, N or F series is available. See the SAIO review for dfo_pop_bc."
))
