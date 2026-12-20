# Open the tinyAM project and run one section at a time, or source this file.
# No fitting, SAM installation or network connection is needed.

## 1. Read the five comparisons ----
library(ggplot2)
library(testthat)

root <- "analysis/sam_equivalence"
folder <- file.path(root, "manuscript")
# To inspect a fresh run of collect_samjr.R instead, uncomment the next line.
# folder <- file.path(root, "results", "review")

checks <- read.csv(file.path(folder, "checks.csv"))
joint <- read.csv(file.path(folder, "joint.csv"))
defaults <- read.csv(file.path(folder, "default_starts.csv"))
abundance <- read.csv(file.path(folder, "abundance.csv"))

labels <- c(
  "nscodbiopro-baseline" = "nscodbiopro\nSupplied biology",
  "nscodXtraSd-standard" = "nscodXtraSd\nStandard catch SD",
  "nscodXtraSd-extra_sd" = "nscodXtraSd\nExtra catch SD",
  "codIN3Ben-baseline" = "codIN3Ben\nAges 1-2 unfished",
  "nscodcovar-ESTMATED" = "nscodcovar\nSurvey AR(1)"
)
models <- names(labels)
print(with(checks, table(case, passed)))
test_that("all 167 numerical checks pass across five specifications", {
  expect_equal(as.integer(table(factor(checks$case, models))), c(33L, 33L, 33L, 33L, 35L))
  expect_equal(anyDuplicated(checks[c("case", "test")]), 0L)
  expect_equal(nrow(checks), 167L)
  expect_true(all(checks$passed & checks$difference <= checks$tolerance))
})

## 2. Evaluate the same joint negative log-likelihood (NLL) ----
# joint_1 uses the SAM estimates, joint_2 the same perturbation in both packages.
# The derivatives use max(abs(tinyAM - SAM) / (1 + abs(SAM))) on aligned scales.
joint$gap <- abs(joint$tinyAM - joint$SAM)
# View(joint) or print(joint, digits = 17) to see both NLLs at each point.
derivatives <- subset(checks, grepl("^(gradient|hessian)_", test))
derivatives$quantity <- sub("_[12]$", "", derivatives$test)
print(joint[which.max(joint$gap), c("case", "test", "SAM", "tinyAM", "gap")],
      digits = 10, row.names = FALSE)
print(aggregate(difference ~ quantity, derivatives, max), row.names = FALSE)
test_that("both evaluations agree with the recorded joint and derivative checks", {
  expect_setequal(joint$case, models)
  expect_true(all(with(joint, table(case, test)) == 1))
  expect_equal(nrow(joint), 10L)
  expect_equal(nrow(derivatives), 20L)
  expect_equal(joint$gap, joint$difference, tolerance = 1e-14)
  recorded <- merge(joint, checks, by = c("case", "test"))
  expect_equal(nrow(recorded), 10L)
  expect_equal(recorded$difference.x, recorded$difference.y, tolerance = 1e-14)
})

## 3. Compare the independent fits from tinyAM defaults ----
# The optimized_objective check in checks.csv used SAM starts. For the
# manuscript, compare the two optimized marginal NLLs from default_starts.csv.
defaults$gap <- abs(defaults$tinyAM - defaults$SAM)
print(defaults[c("case", "SAM", "tinyAM", "gap", "converged", "pdHess")],
      digits = 9, row.names = FALSE)
test_that("all five default-start fits converge with positive-definite Hessians", {
  expect_identical(defaults$case, models)
  expect_true(all(defaults$converged & defaults$pdHess))
  expect_equal(defaults$gap, defaults$difference, tolerance = 1e-14)
})

## 4. Find the age and year of the largest abundance difference ----
# Each of the five models has three paired refits. Positive means tinyAM is higher.
abundance$percent <- 100 * (abundance$tinyAM / abundance$SAM - 1)
last <- with(abundance, ave(year, case, FUN = max))
terminal <- with(abundance, ave(year, interaction(case, test, drop = TRUE), FUN = max))
abundance$trial <- factor(last - terminal, levels = 0:2,
  labels = c("Perturbed starts", "Omit last year", "Omit last two years"))

abundance$model <- factor(abundance$case, levels = models, labels = labels)
ranked <- abundance[order(-abs(abundance$percent)), ]
peaks <- ranked[!duplicated(ranked[c("case", "test")]), ]
peak <- peaks[1, ]
# View(peaks) for all 15 refits, or View(ranked) for every age and year.
print(peak[c("case", "trial", "year", "age", "percent")], digits = 10, row.names = FALSE)
test_that("all 15 peaks reproduce the relative abundance checks", {
  expect_equal(anyDuplicated(abundance[c("case", "test", "year", "age")]), 0L)
  expect_setequal(abundance$case, models)
  expect_equal(nrow(abundance), 5016L)
  expect_true(all(is.finite(abundance$percent)))
  expect_identical(abundance$test, ifelse(last == terminal, "perturbed_N", paste0("retro_", terminal, "_N")))
  expect_true(all(with(peaks, table(case, trial)) == 1))
  paired <- merge(peaks, checks, by = c("case", "test"))
  expect_equal(nrow(paired), 15L)
  expect_equal(abs(paired$percent), 100 * paired$difference)
})

## 5. Trace the maxima reported in the manuscript ----
# Round only for display. Numerical test tolerances are in checks$tolerance.
by_model <- data.frame(
  case = models,
  joint = tapply(joint$gap, joint$case, max)[models],
  gradient = with(subset(derivatives, quantity == "gradient"), tapply(difference, case, max))[models],
  hessian = with(subset(derivatives, quantity == "hessian"), tapply(difference, case, max))[models],
  marginal = defaults$gap,
  percent = tapply(abs(abundance$percent), abundance$case, max)[models]
)
print(by_model, digits = 3, row.names = FALSE)
reported <- by_model[c("joint", "marginal", "percent")]
comparison <- data.frame(metric = names(reported), case = models[sapply(reported, which.max)],
                         largest = sapply(reported, max))
comparison$rounded <- signif(comparison$largest, 2)
print(comparison, digits = 10, row.names = FALSE)
if (folder == file.path(root, "manuscript")) {
  test_that("the model maxima reproduce the manuscript calculations before rounding", {
    source("analysis/manuscript/sam-results.R", local = TRUE, chdir = TRUE)
    expect_identical(comparison$largest, c(sam_joint_max, sam_marginal_max, sam_abundance_pct))
  })
}

## 6. Compare all five models at a glance ----
cells <- stack(by_model[-1])
cells$case <- factor(rep(by_model$case, times = ncol(by_model) - 1L), levels = rev(models))
cells$largest <- with(cells, values == ave(values, ind, FUN = max))
cells$number <- ifelse(cells$ind == "percent", sprintf("%.6f%%", cells$values),
                       sprintf("%.3e", cells$values))

navy <- "#003E56"
teal <- "#007975"
ink <- "#234253"
maxima <- sprintf("Rounded maxima were %s for joint NLL, %s for marginal NLL and %s%% for abundance.",
                  comparison$rounded[1], comparison$rounded[2], comparison$rounded[3])
overview <- ggplot(cells, aes(ind, case)) +
  geom_tile(aes(fill = largest), width = 0.98, height = 0.94) +
  geom_text(aes(label = number, colour = largest), size = 4.2, fontface = "bold") +
  scale_fill_manual(values = c("#EAF3F4", teal), guide = "none") +
  scale_colour_manual(values = c(ink, "white"), guide = "none") +
  scale_x_discrete(position = "top", expand = c(0, 0),
    labels = c("Joint NLL\nTwo points", "Gradient\nScaled", "Hessian\nScaled",
               "Marginal NLL\nDefault starts", "Abundance\nThree refits")) +
  scale_y_discrete(labels = labels, expand = c(0, 0)) +
  labs(x = NULL, y = NULL, title = "How closely does tinyAM reproduce SAM?",
       subtitle = "Each cell shows the largest absolute difference for one model. Teal marks the maximum in each column.",
       caption = paste("NLL = negative log-likelihood. Derivatives are scaled by 1 + |SAM|. Abundance is relative to SAM.",
                       maxima, sep = "\n")) +
  theme_minimal(base_size = 12) +
  theme(panel.grid = element_blank(), axis.text = element_text(colour = ink),
        axis.text.x = element_text(face = "bold"), axis.text.y = element_text(hjust = 1),
        plot.title.position = "plot", plot.caption.position = "plot",
        plot.title = element_text(face = "bold", colour = navy, size = 19),
        plot.subtitle = element_text(colour = ink, margin = margin(b = 16)),
        plot.caption = element_text(colour = ink, hjust = 0, margin = margin(t = 12)),
        plot.margin = margin(15, 18, 12, 18))
if (interactive()) print(overview)

## 7. Locate the differences across years and ages ----
limit <- abs(peak$percent)
age_map <- ggplot(abundance, aes(year, age)) +
  geom_tile(aes(fill = percent)) +
  geom_point(data = peak, shape = 1, size = 4.2, stroke = 1.1, colour = "#142530") +
  facet_grid(model ~ trial, scales = "free_y", space = "free_y", switch = "y") +
  scale_fill_gradient2(low = "#D85D27", mid = "#F2F6F6", high = navy,
    limits = c(-limit, limit), breaks = c(-0.003, 0, 0.003),
    labels = c("-0.003%", "0", "+0.003%"), name = NULL,
    guide = guide_colourbar(barwidth = 16, barheight = 0.6)) +
  scale_x_continuous(expand = c(0, 0), breaks = seq(1970, 2020, 10)) +
  scale_y_continuous(expand = c(0, 0), breaks = seq(1, 10, 2)) +
  labs(x = "Year", y = "Age", title = "Differences in abundance at age",
       subtitle = "Each tile compares the same age and year. Orange indicates lower estimates in tinyAM and blue indicates higher estimates.",
       caption = sprintf("The circle marks the largest difference (%+.6f%%), at age %d in %d. White space falls outside the fitted years.",
                         peak$percent, peak$age, peak$year)) +
  theme_minimal(base_size = 12) +
  theme(panel.grid = element_blank(), panel.spacing = grid::unit(8, "pt"),
        strip.placement = "outside", strip.text = element_text(face = "bold", colour = navy),
        strip.text.y.left = element_text(angle = 0, hjust = 1), legend.position = "bottom",
        axis.text = element_text(colour = ink), axis.title = element_text(colour = ink),
        plot.title.position = "plot", plot.caption.position = "plot",
        plot.title = element_text(face = "bold", colour = navy, size = 19),
        plot.subtitle = element_text(colour = ink, margin = margin(b = 10)),
        plot.caption = element_text(colour = ink, hjust = 0),
        plot.margin = margin(15, 18, 12, 18))
if (interactive()) print(age_map)

## 8. Choose a model and age to inspect in detail ----
# Try model_id <- models[3] and age_id <- 4, then rerun the lines below.
model_id <- peak$case
age_id <- peak$age
detail <- subset(abundance, case == model_id & age == age_id)
stopifnot(nrow(detail) > 0)
selected_peak <- detail[which.max(abs(detail$percent)), ]
print(selected_peak[c("year", "trial", "SAM", "tinyAM", "percent")], digits = 12, row.names = FALSE)
# View(detail) shows the paired estimates for every year.
series <- ggplot(detail, aes(x = year)) +
  geom_line(aes(y = SAM, colour = "SAM"), linewidth = 0.8) +
  geom_point(aes(y = tinyAM, colour = "tinyAM"), shape = 1, size = 2.4, stroke = 0.9) +
  facet_wrap(~trial, nrow = 1) +
  scale_colour_manual(values = c(SAM = navy, tinyAM = "#D85D27")) +
  scale_y_continuous(labels = scales::label_comma()) +
  labs(x = "Year", y = "Abundance (thousand fish)", colour = NULL,
       title = paste(model_id, "at age", age_id),
       subtitle = sprintf("The largest difference was %+.6f%% in %d (%s).",
                          selected_peak$percent, selected_peak$year, selected_peak$trial)) +
  theme_minimal(base_size = 12) +
  theme(legend.position = "top", plot.title = element_text(face = "bold", colour = navy),
        plot.title.position = "plot", plot.margin = margin(15, 18, 12, 18))
if (interactive()) print(series)

## 9. Save the summaries and the selected series next to the tables ----
ggsave(file.path(folder, "overview.png"), overview, width = 11.5, height = 5.8, dpi = 140, bg = "white")
ggsave(file.path(folder, "abundance.png"), age_map, width = 11.5, height = 8.5, dpi = 140, bg = "white")
ggsave(file.path(folder, "series.png"), series, width = 11.5, height = 4.5, dpi = 140, bg = "white")
cat("Saved overview.png, abundance.png and series.png in", folder, "\n")
