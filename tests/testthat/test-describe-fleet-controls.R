test_that("projection descriptions pair controls with their fleet and year", {
  describe <- function(settings) {
    description_test_fit(data = sim_cod_obs, years = 1:7, ages = 2:8,
      R_settings = list(process = "rw", mu_form = NULL),
      F_settings = list(process = "cor_rw", mu_form = NULL),
      index_settings = list(q_form = ~ survey), proj_settings = settings)
  }
  shift <- describe(list(n_proj = 2,
    F_mult = list(Trawl = 0, Longline = 1, Gillnet = c(1.1, 1.2))))
  md <- describe_model(shift)
  expect_length(.model_description_missing(shift), 0L)
  expect_match(md, "`Gillnet` (8 = 1.1, 9 = 1.2)", fixed = TRUE)
  expect_match(md, "`Trawl` (8 = 0, 9 = 0)", fixed = TRUE)
  expect_match(md, "k_{h,f} F_{a,Y,f}", fixed = TRUE)
  expect_match(md, "closes that fleet")
  expect_true(any(grepl("F multipliers by fleet", .model_structure_spec(shift$dat)$cards$ssb$lines)))

  targets <- rbind("9" = c(Longline = 500, Trawl = 0, Gillnet = 300),
                   "8" = c(Longline = 450, Trawl = 0, Gillnet = 250))
  quotas <- describe(list(n_proj = 2, catch = targets))
  md <- describe_model(quotas)
  expect_length(.model_description_missing(quotas), 0L)
  expect_match(md, "Catch biomass targets (`tonnes`) by fleet", fixed = TRUE)
  expect_match(md, "`Longline` (8 = 450, 9 = 500)", fixed = TRUE)
  expect_match(md, "solves for all fleet multipliers together")
  expect_true(any(grepl("catch targets by fleet", .model_structure_spec(quotas$dat)$cards$ssb$lines)))
  card <- .model_description_markdown(list(.model_description_projections(quotas$dat)),
    concise = TRUE)
  expect_match(card, "`Gillnet` (8 = 250, 9 = 300)", fixed = TRUE)
  expect_match(card, "C^{\\mathrm{mass}}_{y,f}", fixed = TRUE)
  expect_match(card, "k_{h,f} F_{a,Y,f}", fixed = TRUE)

  common <- describe(list(n_proj = 2, catch = 750))
  expect_match(describe_model(common), "k_h F_{a,Y,f}", fixed = TRUE)
})
