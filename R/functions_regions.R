# functions_regions.R
# Assign a location (tide gauge or runup record) to a PTWC forecast region and to an
# ocean basin. Used by 02_ncei_runups.R and 03_build_dataset.R.

suppressPackageStartupMessages(library(sf))

# PTWC forecast region from the Natural Earth (1:10m) admin-0 name and the coordinates.
# PTWC uses separate regions for parts of some countries (Hawaii, the Federated States
# of Micronesia, the Kermadec Islands, U.S. Pacific islands).
assign_region <- function(admin, lat, lon) {
  lon360 <- ifelse(lon < 0, lon + 360, lon)
  a <- toupper(admin); r <- a
  usa <- a == "UNITED STATES OF AMERICA"; umi <- a == "UNITED STATES MINOR OUTLYING ISLANDS"
  fsm <- a == "FEDERATED STATES OF MICRONESIA"
  r[usa | umi] <- NA_character_            # continental US and Alaska are not in the non-U.S. products
  r[usa & lat > 18 & lat < 23 & lon > -161 & lon < -154] <- "HAWAII"
  r[usa & lat >= 23 & lat < 27.5 & lon < -161] <- "NORTHWESTERN HAWAIIAN ISLANDS"
  r[(usa | umi) & abs(lat - 28.2) < 0.5 & abs(lon + 177.4) < 0.5] <- "MIDWAY ISLAND"
  r[umi & abs(lat - 16.7) < 0.5] <- "JOHNSTON ATOLL"
  r[umi & abs(lat - 19.3) < 0.5] <- "WAKE ISLAND"
  r[umi & abs(lat - 5.9) < 0.5] <- "PALMYRA ISLAND"
  r[umi & abs(lat + 0.4) < 0.5 & abs(lon + 160) < 0.5] <- "JARVIS ISLAND"
  r[umi & abs(lat - 0.5) < 0.6 & abs(lon + 176.5) < 0.5] <- "HOWLAND AND BAKER"
  r[fsm & lon360 < 142] <- "YAP"
  r[fsm & lon360 >= 142 & lon360 < 155] <- "CHUUK"
  r[fsm & lon360 >= 155 & lon360 < 161] <- "POHNPEI"
  r[fsm & lon360 >= 161] <- "KOSRAE"
  r[a == "NEW ZEALAND" & lat > -32 & lat < -28] <- "KERMADEC ISLANDS"
  r[a == "NORTHERN MARIANA ISLANDS"] <- "NORTHERN MARIANAS"
  r[a == "SOUTH KOREA"] <- "REPUBLIC OF KOREA"
  r[a == "NORTH KOREA"] <- "DPR OF KOREA"
  r
}

# Ocean basin from the name of the nearest Natural Earth marine polygon. PTWC Pacific
# messages are verified with Pacific locations, Caribbean messages with Caribbean and
# Atlantic locations; Southern Ocean locations (Antarctica, Drake Passage) count for both.
pac <- c("South Pacific Ocean", "North Pacific Ocean", "Philippine Sea", "South China Sea", "Coral Sea",
         "Sea of Japan", "Taiwan Strait", "East China Sea", "Inner Seas", "Tasman Sea", "Sea of Okhotsk",
         "Golfo Corcovado", "Estrecho de Magellanes", "Golfo de Guayaquil", "Golfo de Tehuantepec",
         "Golfo de California", "Golfo de Penas", "Golfo de Panam\u00e1", "Salish Sea", "Hecate Strait",
         "Queen Charlotte Strait", "Dixon Entrance", "Gulf of Alaska", "Bering Sea", "Gulf of Kamchatka",
         "Gulf of Anadyr'", "Molucca Sea", "Bismarck Sea", "Solomon Sea", "Bay of Plenty", "Cook Strait",
         "Banda Sea", "Ceram Sea", "Halmahera Sea", "Gulf of Tomini", "Davao Gulf", "Sulu Sea", "Celebes Sea",
         "Bohol Sea", "Korea Strait", "Tsugaru Strait", "Yellow Sea", "Bo Hai", "Gulf of Tonkin",
         "Gulf of Papua", "Torres Strait")
south <- c("SOUTHERN OCEAN", "Bransfield Strait", "Marguerite Bay", "Drake Passage")
atl <- c("Caribbean Sea", "North Atlantic Ocean", "Gulf of Mexico", "Gulf of Honduras", "Bah\u00eda de Campeche",
         "Golfo de Urab\u00e1", "Sargasso Sea")
basin_of_sea <- function(sea) fcase(sea %in% pac, "pacific", sea %in% atl, "atlantic_caribbean",
                                      sea %in% south, "southern", default = "other")

load_geo <- function(raw, fetch) {
  nz <- file.path(raw, "naturalearth", "ne_10m_admin_0_countries.zip")
  mz <- file.path(raw, "naturalearth", "ne_10m_geography_marine_polys.zip")
  dir.create(dirname(nz), recursive = TRUE, showWarnings = FALSE)
  if (!fetch("https://naciscdn.org/naturalearth/10m/cultural/ne_10m_admin_0_countries.zip", nz)) stop("Natural Earth countries")
  if (!fetch("https://naciscdn.org/naturalearth/10m/physical/ne_10m_geography_marine_polys.zip", mz)) stop("Natural Earth marine")
  for (z in c(nz, mz)) if (!dir.exists(sub("\\.zip$", "", z))) unzip(z, exdir = sub("\\.zip$", "", z))
  sf_use_s2(TRUE)
  ne <- st_make_valid(st_read(list.files(sub("\\.zip$", "", nz), "\\.shp$", full.names = TRUE)[1], quiet = TRUE)[, "ADMIN"])
  sf_use_s2(FALSE)
  mar <- st_make_valid(st_read(list.files(sub("\\.zip$", "", mz), "\\.shp$", full.names = TRUE)[1], quiet = TRUE)[, "name"])
  sf_use_s2(TRUE)
  list(ne = ne, mar = mar)
}

# region, basin and distance to land for a table with columns lat, lon
locate <- function(dt, geo) {
  pts <- st_as_sf(dt[, .(lon, lat)], coords = c("lon", "lat"), crs = 4326)
  nn <- st_nearest_feature(pts, geo$ne)
  admin <- geo$ne$ADMIN[nn]
  dist_km <- as.numeric(st_distance(pts, geo$ne[nn, ], by_element = TRUE)) / 1000
  sf_use_s2(FALSE)
  sea <- geo$mar$name[suppressMessages(st_nearest_feature(pts, geo$mar))]
  sf_use_s2(TRUE)
  region <- assign_region(admin, dt$lat, dt$lon)
  region[dist_km > 50] <- NA_character_
  data.table(ne_admin = admin, dist_land_km = dist_km, region = region, sea = sea, basin = basin_of_sea(sea))
}
