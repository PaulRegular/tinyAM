library(tinyAM)
library(dplyr)
library(ggplot2)

out_dir <- "analysis/case_study/outputs"
models <- readRDS(file.path(out_dir, "models.rds"))
model_names <- c("scaa", "sam", "ncam")

## ---- rv-residuals
resid <- bind_rows(
  lapply(models[model_names], residuals, type = "quantile"),
  .id = "model"
) |>
  filter(type == "index", survey == "Fall 2J3KL", is.finite(residual)) |>
  mutate(
    model = factor(model, levels = model_names),
    sign = if_else(residual > 0, "+", "-"),
    abs_res = abs(residual)
  )

## ---- residual-bubbles
p_resid <- ggplot(resid, aes(year, age)) +
  geom_point(aes(size = abs_res, fill = sign), colour = "white", shape = 21, stroke = 0.5) +
  facet_wrap(~model, nrow = 1, drop = FALSE) +
  scale_fill_manual(values = setNames(tam_pal(2), c("+", "-")),
                    name = "Sign") +
  scale_size_area(max_size = 4.5, name = "|Quantile residual|") +
  scale_x_continuous(breaks = seq(1985, 2025, 10)) +
  scale_y_continuous(breaks = seq(2, 14, 2)) +
  guides(
    fill = guide_legend(override.aes = list(size = 3)),
    size = guide_legend(override.aes = list(fill = "grey40"))
  ) +
  labs(x = "Year", y = "Age") +
  theme_bw(base_size = 11) +
  theme(
    panel.grid.minor = element_blank(),
    strip.background = element_blank(),
    strip.text = element_text(family = "mono", face = "bold", size = 12),
    legend.position = "bottom"
  )

print(p_resid)

ggsave(file.path(out_dir, "rv_residuals.png"), p_resid,
       width = 10, height = 3.5, bg = "white", dpi = 300)



## ---- tidy-models
out <- tidy_tam(model_list = models[model_names],
                process_residuals = FALSE)

model_cols <- setNames(tam_pal(length(model_names)), model_names)

## ---- ssb
ssb <- out$pop$ssb |>
  filter(!is_proj) |>
  mutate(
    model = factor(model, levels = model_names),
    across(c(est, lwr, upr), ~ .x / 1000)
  )

p_ssb <- ggplot(ssb, aes(year, est, colour = model, fill = model)) +
  geom_ribbon(aes(ymin = lwr, ymax = upr), alpha = 0.12, colour = NA) +
  geom_line(linewidth = 0.6) +
  scale_colour_manual(values = model_cols) +
  scale_fill_manual(values = model_cols) +
  scale_x_continuous(breaks = seq(1985, 2025, 10), expand = expansion(mult = c(0.005, 0.005))) +
  scale_y_continuous(limits = c(0, NA),
                     expand = expansion(mult = c(0, 0.04))) +
  labs(x = "Year", y = "SSB (kt)", colour = NULL, fill = NULL) +
  theme_classic(base_size = 11) +
  theme(
    legend.position = "top",
    legend.key.width = grid::unit(8, "mm"),
    legend.text = element_text(family = "mono", face = "bold", size = 12),
    axis.text = element_text(),
    axis.line = element_blank(),
    axis.ticks = element_line(),
    panel.border = element_rect(fill = NA),
    plot.margin = margin(t = 5, r = 15, b = 5, l = 5)
  )

print(p_ssb)

ggsave(file.path(out_dir, "ssb.png"), p_ssb,
       width = 6, height = 3.5, bg = "white", dpi = 300)


