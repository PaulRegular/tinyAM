fit_stage <- "source_readiness"
background <- c(
  "### NAFO Division 3M beaked redfish: age-specific inputs are not available", "",
  print_sources(source$assessment), "",
  "The latest recoverable full age-based assessment is the 2024 XSA for beaked redfish (*Sebastes mentella* and *S. fasciatus*), using ages 4–19+. The detailed assessment report SCR 24/032 is not accessible in the catalogue, and the available summary does not provide the annual age-specific commercial catch, survey index, stock weight or maturity matrices.",
  "SAIO includes five digitized annual estimates from [Figures 7.4–7.6](https://www.nafo.int/Portals/0/PDFs/sc/2024/scs24-16rev.pdf#page=160) for 1989–2023. These cover biomass and abundance at ages 4+, female SSB, mean F over ages 6–16 and recruitment at age 4. Total catches and projections are stored separately.",
  "No age-based tinyAM data, fit or Official–tinyAM comparison can be constructed without inventing inputs. Revisit if the detailed assessment tables or model files become accessible."
)
cli::cli_abort(c(
  "NAFO 3M beaked redfish is blocked before fitting because annual age-specific inputs are unavailable.",
  "x" = "Published total catch and scenario projections do not supply catch-at-age, survey indices, weights or maturity.",
  "i" = "The five historical curves describe fitted results. They cannot supply missing age-specific inputs."
))
