# 11_fig_rq4.R
# Figure 4 (RQ4): sensitivity of the first-forecast verification. False alarm ratio and
# hit rate at 0.3 m and the multi-category Heidke skill score for alternative observations,
# event sets and periods, with 95% event-bootstrap intervals; the grey band in each panel
# is the leave-one-event-out range of the main version.
# Output: output/figures/fig4_rq4.{png,pdf}

suppressPackageStartupMessages({ library(data.table); library(ggplot2) })

root <- getwd()
if (!dir.exists(file.path(root, "data"))) stop("Run from the project root folder")
tab <- file.path(root, "output", "tables")
fig_dir <- file.path(root, "output", "figures"); dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
source(file.path(root, "R", "functions_plot.R"))

s <- fread(file.path(tab, "rq4_sensitivity.csv"))
loo <- fread(file.path(tab, "rq4_leave_one_event_out.csv"))
sc <- c(thr03_far = "False alarm ratio (0.3 m)", thr03_pod = "Hit rate (0.3 m)", multi_hss = "Heidke skill score")
s <- s[score %in% names(sc)]; loo <- loo[score %in% names(sc)]
s[, version := fifelse(events == "all events", observations, paste0("Tide gauges, ", events))]
s[version == "NCEI tide gauges", version := "Main: NCEI tide gauges"]
s[, version := gsub("NCEI all records", "NCEI incl. surveys and eyewitness", version)]
s[, version := gsub("([0-9])-([0-9])", "\\1\u2013\\2", version)]
s[, label := sprintf("%s (%d pairs)", version, n_pairs)]
ord <- s[score == "thr03_far"][order(version != "Main: NCEI tide gauges", events != "all events", version)]$label
s[, label := factor(label, levels = rev(ord))]
s[, main := version == "Main: NCEI tide gauges"]
s[, score := factor(sc[score], levels = sc)]; loo[, score := factor(sc[score], levels = sc)]

p <- ggplot(s, aes(estimate, label)) +
  geom_rect(data = loo, aes(xmin = min, xmax = max, ymin = -Inf, ymax = Inf), inherit.aes = FALSE,
            fill = col_grey, alpha = 0.22) +
  geom_errorbarh(aes(xmin = lo95, xmax = hi95, colour = main), height = 0, linewidth = 0.6) +
  geom_point(aes(colour = main, shape = main), size = 1.9) +
  facet_grid(. ~ score, scales = "free_x") +
  scale_colour_manual(values = c(`TRUE` = col_second, `FALSE` = col_main), guide = "none") +
  scale_shape_manual(values = c(`TRUE` = 17, `FALSE` = 16), guide = "none") +
  labs(x = NULL, y = NULL) +
  theme_paper() +
  theme(panel.grid.major.y = element_blank(), panel.spacing = unit(4, "mm"))

save_fig(p, "fig4_rq4", 180, 70, fig_dir)
