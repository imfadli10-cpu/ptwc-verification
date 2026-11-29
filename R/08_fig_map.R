# 08_fig_map.R
# Figure 1: study overview. Epicentres of the PTWC events with threat forecasts that could
# be verified (size = magnitude, colour = product) and the NCEI tide gauges in the
# forecast regions, coloured by the observed maximum height category.
# Robinson projection centred on 160 deg W.
# Output: output/figures/fig1_map.{png,pdf}

suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(sf) })

root <- getwd()
if (!dir.exists(file.path(root, "data"))) stop("Run from the project root folder")
proc <- file.path(root, "data", "processed")
fig_dir <- file.path(root, "output", "figures"); dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
source(file.path(root, "R", "functions_plot.R"))
sf_use_s2(FALSE)
lon0 <- -160
crs <- sprintf("+proj=robin +lon_0=%d +datum=WGS84", lon0)

vt <- fread(file.path(proc, "verification.csv"))
pairs <- vt[!is.na(fc_first)]
ev <- unique(pairs[, .(event_id, eq_lat, eq_lon, magnitude, product,
                       verified = event_id %in% pairs[!is.na(obs_cat_tg), event_id])])
ru <- fread(file.path(proc, "ncei_runups.csv"))
ru <- merge(ru[type == 2 & region != ""], pairs[, .(event_id, region)], by = c("event_id", "region"))
gauges <- ru[, .(h = max(height_m)), by = .(location, lat, lon)]
gauges[, cat := factor(cat_labels[findInterval(h, c(0.3, 1, 3)) + 1], levels = cat_labels)]
setorder(gauges, h)
gauge_shapes <- c(16, 17, 15, 18)                       # shapes repeat the colours for greyscale print

shp <- list.files(file.path(root, "data", "raw", "naturalearth", "ne_10m_admin_0_countries"), "\\.shp$",
                  full.names = TRUE)[1]
land <- st_read(shp, quiet = TRUE)[, "ADMIN"]
land <- st_simplify(st_make_valid(land), dTolerance = 0.05)
land <- st_break_antimeridian(land, lon_0 = lon0)
land <- st_transform(st_make_valid(land), crs)
grat <- st_transform(st_graticule(lon = seq(-180, 180, 30), lat = seq(-60, 60, 30)), crs)
outline <- st_transform(st_cast(st_sfc(st_polygon(list(cbind(
  c(rep(lon0 - 179.999, 181), rep(lon0 + 179.999, 181), lon0 - 179.999),
  c(seq(-90, 90), seq(90, -90), -90)))), crs = 4326), "POLYGON"), crs)

to_xy <- function(lon, lat) {
  lon <- ((lon - lon0 + 180) %% 360) - 180 + lon0                           # wrap to the map window
  st_coordinates(st_transform(st_as_sf(data.frame(lon, lat), coords = c("lon", "lat"), crs = 4326), crs))
}
ev[, c("x", "y") := as.data.table(to_xy(eq_lon, eq_lat))]
gauges[, c("x", "y") := as.data.table(to_xy(lon, lat))]
ev[, product := fifelse(product == "WECA41", "Caribbean (WECA41)", "Pacific (WEPA40)")]
ev[, status := fifelse(verified, "with tide-gauge data", "no tide-gauge data")]

p <- ggplot() +
  geom_sf(data = outline, fill = "#f4f7fb", colour = NA) +
  geom_sf(data = grat, colour = grid_col, linewidth = 0.2) +
  geom_sf(data = land, fill = "#d9d9d9", colour = "white", linewidth = 0.08) +
  lapply(seq_along(cat_labels), function(i)
    geom_point(data = gauges[cat == cat_labels[i]], aes(x, y, colour = cat), shape = gauge_shapes[i],
               size = 0.9, alpha = 0.9)) +
  geom_point(data = ev, aes(x, y, size = magnitude, shape = product, alpha = status),
             fill = "white", colour = ink, stroke = 0.45) +
  geom_sf(data = outline, fill = NA, colour = ink2, linewidth = 0.3) +
  scale_colour_manual("Observed maximum at tide gauge", values = cat_cols, drop = FALSE,
                      guide = guide_legend(order = 1, override.aes = list(size = 2, shape = gauge_shapes))) +
  scale_size_continuous("Magnitude", range = c(1.2, 4), breaks = c(7.2, 7.6, 8.0),
                        guide = guide_legend(order = 2, override.aes = list(shape = 21, fill = "white", colour = ink))) +
  scale_shape_manual("PTWC product", values = c("Pacific (WEPA40)" = 21, "Caribbean (WECA41)" = 24),
                     guide = guide_legend(order = 3, override.aes = list(size = 2.5))) +
  scale_alpha_manual("Event", values = c("with tide-gauge data" = 1, "no tide-gauge data" = 0.35),
                     guide = guide_legend(order = 4, override.aes = list(size = 2.5, shape = 21))) +
  coord_sf(crs = crs, expand = FALSE, datum = NA) +
  theme_paper() +
  theme(axis.title = element_blank(), panel.grid.major = element_blank(),
        legend.position = "bottom", legend.box = "vertical", legend.spacing.y = unit(0.5, "mm"),
        legend.margin = margin(0, 0, 0, 0))

save_fig(p, "fig1_map", 180, 120, fig_dir)
