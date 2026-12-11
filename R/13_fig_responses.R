# 13_fig_responses.R
# Figure 5: what the threat forecasts led to. (a) Highest documented public action for the
# inhabited threat pairs, by forecast class and by the warning chain of the region.
# (b) For every pair in which an evacuation was ordered, the probability that the threat
# was not real under the sampling-corrected model, with 95% bootstrap intervals.
# Output: output/figures/fig5_responses.{png,pdf}

suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork) })

root <- getwd()
if (!dir.exists(file.path(root, "data"))) stop("Run from the project root folder")
tab <- file.path(root, "output", "tables")
fig_dir <- file.path(root, "output", "figures"); dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
source(file.path(root, "R", "functions_plot.R"))

lt <- fread(file.path(tab, "resp_levels.csv"))
pp <- fread(file.path(tab, "resp_pairs.csv"))
ex <- fread(file.path(tab, "resp_expected.csv"))

lev_lab <- c("No public action", "Warning only", "Coastal or marine restriction", "Evacuation ordered")
lev_cols <- setNames(c("#d9d9d9", "#a9cbf2", col_main, col_second), lev_lab)
fc_lab <- c("0.3-1 m" = "Forecast 0.3–1 m", ">= 1 m" = "Forecast ≥ 1 m")
grp_ord <- c("All", "National warning centre", "PTWC international product", "U.S. (PTWC domestic)")
lt[, n_tot := sum(n), by = .(group, fc_class)]
lt[, row := factor(group, levels = rev(grp_ord))]
nlab <- unique(lt[, .(row, fc_class, n_tot)])
lt[, level_label := factor(level_label, levels = rev(lev_lab))]
lt[, fc := factor(fc_lab[fc_class], levels = fc_lab)]
nlab[, fc := factor(fc_lab[fc_class], levels = fc_lab)]

pa <- ggplot(lt, aes(share, row, fill = level_label)) +
  geom_col(width = 0.7, colour = "white", linewidth = 0.2) +
  geom_text(data = nlab, aes(x = 1.02, y = row, label = paste0("n = ", n_tot)), inherit.aes = FALSE,
            hjust = 0, size = 2.4, colour = ink2) +
  facet_grid(. ~ fc) +
  coord_cartesian(xlim = c(0, 1.16), clip = "off") +
  scale_fill_manual(values = lev_cols, breaks = lev_lab, name = NULL) +
  scale_x_continuous(breaks = c(0, 0.5, 1), labels = function(x) paste0(round(100 * x), "%"), expand = c(0, 0)) +
  labs(x = "Share of inhabited threat pairs", y = NULL, tag = "a") +
  theme_paper() +
  theme(panel.grid.major.y = element_blank(), legend.position = "right", panel.spacing = unit(6, "mm"))

ev <- pp[level == 3]
ev[, lab := sprintf("%s M%.1f, %s (%s)", format(as.Date(date), "%Y-%m"), magnitude, tools::toTitleCase(tolower(region)),
                    fifelse(fc_first >= 2, "≥ 1 m", "0.3–1 m"))]
ev <- ev[order(-p_false, date)]
ev[, lab := factor(lab, levels = rev(lab))]
st_lab <- c("observed >= 0.3 m" = "Gauge recorded ≥ 0.3 m", "observed < 0.3 m" = "Gauges recorded < 0.3 m",
            "no gauge record" = "No gauge record")
ev[, st := factor(st_lab[status], levels = st_lab)]
e3 <- ex[action == "Evacuation ordered"]

pb <- ggplot(ev, aes(p_false, lab, colour = st, shape = st)) +
  geom_errorbarh(aes(xmin = p_false_lo95, xmax = p_false_hi95), height = 0, linewidth = 0.5) +
  geom_point(size = 1.8) +
  scale_colour_manual(values = setNames(c(col_grey, col_second, col_main), st_lab), name = NULL) +
  scale_shape_manual(values = setNames(c(16, 17, 15), st_lab), name = NULL) +
  scale_x_continuous(limits = c(0, 1), labels = function(x) paste0(round(100 * x), "%")) +
  labs(x = "Probability that the threat was not real", y = NULL, tag = "b",
       subtitle = sprintf("%d evacuations ordered; expected number for threats that did not occur: %.1f (95%% interval %.1f–%.1f)",
                          e3$n_pairs, e3$expected_not_real, e3$lo95, e3$hi95)) +
  theme_paper() +
  theme(panel.grid.major.y = element_blank(), legend.position = "right",
        plot.subtitle = element_text(colour = ink2, size = 7))

p <- pa / pb + plot_layout(heights = c(0.55, 1))
save_fig(p, "fig5_responses", 180, 175, fig_dir)
