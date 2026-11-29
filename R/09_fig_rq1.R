# 09_fig_rq1.R
# Figure 2 (RQ1).
# a) Contingency table of the first-message PTWC threat category against the observed
#    tide-gauge category (counts; cells shaded by row share).
# b) Observed regional maximum tide-gauge height by forecast category (log scale), one
#    point per event x region pair; shaded bands are the forecast height ranges, colour
#    gives the number of tide gauges in the region.
# Output: output/figures/fig2_rq1.{png,pdf}

suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork) })

root <- getwd()
if (!dir.exists(file.path(root, "data"))) stop("Run from the project root folder")
proc <- file.path(root, "data", "processed")
fig_dir <- file.path(root, "output", "figures"); dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
source(file.path(root, "R", "functions_plot.R"))
set.seed(20261203)

ct <- fread(file.path(root, "output", "tables", "rq1_contingency.csv"))[forecast == "first"]
ct[, share := n / sum(n), by = fc_cat]
ct[, `:=`(fc = factor(cat_labels[fc_cat + 1], levels = cat_labels), ob = factor(cat_labels[obs_cat + 1], levels = cat_labels))]
ct[, txt := ifelse(n > 0, as.character(n), "–")]
row_n <- ct[, .(n = sum(n)), by = fc]

pa <- ggplot(ct, aes(ob, fc)) +
  geom_tile(aes(fill = share), colour = "white", linewidth = 0.8) +
  geom_tile(data = ct[fc_cat == obs_cat], fill = NA, colour = ink, linewidth = 0.5) +
  geom_text(aes(label = txt, colour = share > 0.55), size = 3) +
  geom_text(data = row_n, aes(x = 4.62, y = fc, label = paste0("n = ", n)), colour = ink2, size = 2.4, hjust = 0) +
  scale_fill_gradient(low = "#eef4fc", high = col_main, limits = c(0, 1), guide = "none") +
  scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = ink), guide = "none") +
  scale_x_discrete("Observed (tide gauges)", expand = c(0, 0)) +
  scale_y_discrete("PTWC forecast (first message)", expand = c(0, 0)) +
  coord_cartesian(xlim = c(0.5, 4.5), clip = "off") +
  labs(tag = "a") +
  theme_paper() +
  theme(panel.grid.major = element_blank(), plot.margin = margin(5, 30, 5, 5),
        axis.text.x = element_text(angle = 0))

vt <- fread(file.path(proc, "verification.csv"))
d <- vt[!is.na(fc_first) & !is.na(obs_tg)]
d[, `:=`(fc = factor(cat_labels[fc_first + 1], levels = cat_labels),
         gauges = cut(n_tg, c(0, 1, 3, Inf), labels = c("1", "2–3", "> 3")))]
d[, h := pmax(obs_tg, 0.01)]
bands <- data.table(fc = factor(cat_labels, levels = cat_labels), lo = c(0.01, 0.3, 1, 3), hi = c(0.3, 1, 3, 20))
gcols <- c("1" = "#ee7fac", "2–3" = "#6a4ce2", "> 3" = "#00b894")

pb <- ggplot(d, aes(fc, h)) +
  geom_rect(data = bands, aes(xmin = as.integer(fc) - 0.42, xmax = as.integer(fc) + 0.42, ymin = lo, ymax = hi),
            inherit.aes = FALSE, fill = "#eef4fc", colour = NA) +
  geom_hline(yintercept = c(0.3, 1, 3), colour = ink2, linewidth = 0.25, linetype = "22") +
  geom_jitter(aes(colour = gauges, shape = gauges), width = 0.22, height = 0, size = 1.4, alpha = 0.85) +
  scale_y_log10("Observed regional maximum (m)", breaks = c(0.01, 0.03, 0.1, 0.3, 1, 3, 10),
                labels = c("0.01", "0.03", "0.1", "0.3", "1", "3", "10")) +
  scale_x_discrete("PTWC forecast (first message)", drop = FALSE) +
  scale_colour_manual("Tide gauges in region", values = gcols) +
  scale_shape_manual("Tide gauges in region", values = c(16, 17, 15)) +
  coord_cartesian(ylim = c(0.01, 12)) +
  labs(tag = "b") +
  theme_paper() +
  theme(legend.position = "bottom", panel.grid.major.x = element_blank())

p <- pa + pb + plot_layout(widths = c(1, 1.15))
save_fig(p, "fig2_rq1", 180, 88, fig_dir)
