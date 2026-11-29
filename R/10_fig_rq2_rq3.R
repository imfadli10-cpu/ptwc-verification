# 10_fig_rq2_rq3.R
# Figure 3 (RQ2 and RQ3).
# a) Share of threat forecasts (>= 0.3 m) recorded as false alarms, by number of tide
#    gauges in the region, forecast category, distance of the nearest gauge from the
#    source and magnitude; points with 95% event-bootstrap intervals.
# b) Probability that a real threat (regional maximum >= 0.3 m at >= 5 gauges) would be
#    recorded below 0.3 m if only k randomly chosen gauges had existed (hypergeometric,
#    95% event-bootstrap band), with the observed false-alarm shares for 1, 2-3 and > 3
#    gauges.
# c) False alarm ratio without and with the gauge-sampling correction, overall and by
#    forecast category.
# Output: output/figures/fig3_rq2_rq3.{png,pdf}

suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork) })

root <- getwd()
if (!dir.exists(file.path(root, "data"))) stop("Run from the project root folder")
tab <- file.path(root, "output", "tables")
fig_dir <- file.path(root, "output", "figures"); dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
source(file.path(root, "R", "functions_plot.R"))

rates <- fread(file.path(tab, "rq2_rates.csv"))
rates <- rates[variable %in% c("ntg", "fc", "dist", "mag")]
rates[, variable := factor(c(ntg = "Tide gauges", fc = "Forecast", dist = "Nearest gauge", mag = "Magnitude")[variable],
                           levels = c("Tide gauges", "Forecast", "Nearest gauge", "Magnitude"))]
rates[, level := gsub("-", "–", level)]
rates[, level := gsub(">=", "≥", level)]
rates[, level := sub("^([<>])([0-9])", "\\1 \\2", level)]
rates[, lab := sprintf("%s  (%d/%d)", level, false_alarms, n)]
ord <- c("1 gauge", "2–3 gauges", "> 3 gauges", "0.3–1 m", "≥ 1 m", "< 300 km", "300–1000 km", "> 1000 km",
         "M < 7.5", "M 7.5–7.9", "M ≥ 8.0")
rates[, level := factor(level, levels = rev(ord))]
setorder(rates, level)
rates[, lab := factor(lab, levels = unique(lab))]
overall <- fread(file.path(tab, "rq3_correction.csv"))[version == "uncorrected" & forecast_class == "all", far]

pa <- ggplot(rates, aes(rate, lab)) +
  geom_vline(xintercept = overall, colour = ink2, linewidth = 0.3, linetype = "22") +
  geom_errorbarh(aes(xmin = lo95, xmax = hi95), height = 0, colour = col_main, linewidth = 0.6) +
  geom_point(colour = col_main, size = 1.8) +
  facet_grid(variable ~ ., scales = "free_y", space = "free_y", switch = "y") +
  scale_x_continuous("Share recorded as false alarm", limits = c(0, 1), breaks = seq(0, 1, 0.25),
                     labels = c("0", "0.25", "0.5", "0.75", "1")) +
  labs(y = NULL, tag = "a") +
  theme_paper() +
  theme(strip.placement = "outside", strip.text.y.left = element_text(angle = 90, size = 7),
        panel.grid.major.y = element_blank())

smp <- fread(file.path(tab, "rq2_sampling.csv"))
obs_pts <- rates[variable == "Tide gauges"][, k := c(`1 gauge` = 1, `2–3 gauges` = 2.5, `> 3 gauges` = 5)[as.character(level)]]
pb <- ggplot(smp, aes(k_gauges, p_recorded_as_false_alarm)) +
  geom_ribbon(aes(ymin = lo95, ymax = hi95), fill = col_main, alpha = 0.18) +
  geom_line(colour = col_main, linewidth = 0.8) +
  geom_point(colour = col_main, size = 1.6) +
  geom_errorbar(data = obs_pts, aes(x = k, ymin = lo95, ymax = hi95), inherit.aes = FALSE,
                width = 0, colour = col_second, linewidth = 0.6) +
  geom_point(data = obs_pts, aes(x = k, y = rate), inherit.aes = FALSE, colour = col_second, size = 2, shape = 17) +
  annotate("text", x = 2.65, y = 0.99, label = "observed false-alarm\nshare", colour = col_second, size = 2.5, hjust = 0, vjust = 1, lineheight = 0.9) +
  annotate("text", x = 3.1, y = 0.42, label = "real threats missed\nby k gauges", colour = col_main, size = 2.5,
           hjust = 0, lineheight = 0.9) +
  scale_x_continuous("Number of tide gauges in region (k)", breaks = 1:5,
                     labels = c("1", "2", "3", "4", "5")) +
  scale_y_continuous("P(recorded below 0.3 m)", limits = c(0, 1), breaks = seq(0, 1, 0.25),
                     labels = c("0", "0.25", "0.5", "0.75", "1")) +
  labs(tag = "b") +
  theme_paper()

cor <- fread(file.path(tab, "rq3_correction.csv"))
cor[, version := factor(c(uncorrected = "none", corrected_half_q = "half", corrected = "full")[version],
                        levels = c("none", "half", "full"))]
cor[, forecast_class := factor(c(all = "All threats", `0.3-1 m` = "Forecast 0.3–1 m", `>= 1 m` = "Forecast ≥ 1 m")[forecast_class],
                               levels = c("All threats", "Forecast 0.3–1 m", "Forecast ≥ 1 m"))]
vcols <- c("none" = col_grey, "half" = "#8fbdf0", "full" = col_main)
pc <- ggplot(cor, aes(far, forecast_class, colour = version, shape = version)) +
  geom_errorbarh(aes(xmin = lo95, xmax = hi95), height = 0, linewidth = 0.6,
                 position = position_dodge(width = 0.6)) +
  geom_point(size = 1.8, position = position_dodge(width = 0.6)) +
  scale_colour_manual("Correction", values = vcols) +
  scale_shape_manual("Correction", values = c(none = 16, half = 17, full = 15)) +
  scale_y_discrete(limits = rev(levels(cor$forecast_class))) +
  scale_x_continuous("False alarm ratio", limits = c(0, 1), breaks = seq(0, 1, 0.25),
                     labels = c("0", "0.25", "0.5", "0.75", "1")) +
  labs(y = NULL, tag = "c") +
  theme_paper() +
  theme(legend.position = c(0.84, 0.2), legend.background = element_rect(fill = "white", colour = NA),
        legend.key.height = unit(3, "mm"), panel.grid.major.y = element_blank())

p <- pa + (pb / pc + plot_layout(heights = c(1, 0.9))) + plot_layout(widths = c(1, 1))
save_fig(p, "fig3_rq2_rq3", 180, 130, fig_dir)
