# 02_ncei_runups.R
# Observed tsunami heights from the NOAA NCEI Global Historical Tsunami Database
# (tsunami events and runups, https://doi.org/10.7289/V5PN93H7), accessed through
# the NCEI Hazard Service API.
#
# 1. Each PTWC event is matched to the NCEI tsunami event with origin time within
#    6 h and epicentre within 300 km (closest in time).
# 2. All runup records of the matched events are downloaded. A record gives the
#    maximum water height at a location from a tide gauge, eyewitness account or
#    post-event survey. Deep-ocean (DART) records and records flagged as doubtful are
#    removed.
# 3. Each record is assigned to a PTWC forecast region and an ocean basin
#    (functions_regions.R).
#
# Outputs: data/processed/ncei_events_matched.csv, data/processed/ncei_runups.csv

suppressPackageStartupMessages({ library(data.table); library(jsonlite) })

root <- getwd()
if (!dir.exists(file.path(root, "data"))) stop("Run from the project root folder")
raw <- file.path(root, "data", "raw")
ncei_dir <- file.path(raw, "ncei"); dir.create(ncei_dir, recursive = TRUE, showWarnings = FALSE)
proc <- file.path(root, "data", "processed")
api <- "https://www.ngdc.noaa.gov/hazel/hazard-service/api/v1/tsunamis"

fetch <- function(url, dest, tries = 4) {
  if (file.exists(dest) && file.size(dest) > 0) return(TRUE)
  for (i in seq_len(tries)) {
    ok <- tryCatch({ download.file(url, dest, quiet = TRUE, mode = "wb"); TRUE },
                   error = function(e) FALSE, warning = function(w) FALSE)
    if (ok && file.exists(dest) && file.size(dest) > 0) return(TRUE)
    Sys.sleep(2^i)
  }
  FALSE
}
get_pages <- function(path, query, tag) {
  out <- list(); p <- 1
  repeat {
    dest <- file.path(ncei_dir, sprintf("%s_p%d.json", tag, p))
    if (!fetch(sprintf("%s/%s?%s&itemsPerPage=200&page=%d", api, path, query, p), dest)) stop("NCEI download failed: ", tag)
    r <- fromJSON(dest)
    if (length(r$items)) out[[p]] <- as.data.table(r$items)
    if (p >= r$totalPages) break
    p <- p + 1
  }
  rbindlist(out, fill = TRUE)
}
source(file.path(root, "R", "functions_regions.R"))

# ---- 1. match PTWC events to NCEI tsunami events -------------------------------------
msgs <- fread(file.path(proc, "messages.csv"))
pe <- msgs[!is.na(origin_time_utc), .(origin = as.POSIXct(origin_time_utc[1], tz = "UTC"),
                                      eq_lat = eq_lat[1], eq_lon = eq_lon[1], product = product[1]),
           by = event_id]
ne <- get_pages("events", "minYear=2017&maxYear=2025", "events_2017_2025")
ne <- ne[!is.na(month) & !is.na(day) & !is.na(latitude) & !is.na(longitude)]
ne[, time := as.POSIXct(sprintf("%04d-%02d-%02d %02d:%02d:00", year, month, day,
                                fifelse(is.na(hour), 0L, as.integer(hour)),
                                fifelse(is.na(minute), 0L, as.integer(minute))), tz = "UTC")]
hav <- function(la1, lo1, la2, lo2) {
  r <- pi / 180; a <- sin((la2 - la1) * r / 2)^2 + cos(la1 * r) * cos(la2 * r) * sin((lo2 - lo1) * r / 2)^2
  2 * 6371 * asin(pmin(1, sqrt(a)))
}
match <- rbindlist(lapply(seq_len(nrow(pe)), function(i) {
  e <- pe[i]
  dt_h <- abs(as.numeric(difftime(ne$time, e$origin, units = "hours")))
  d_km <- hav(e$eq_lat, e$eq_lon, ne$latitude, ne$longitude)
  k <- which(dt_h <= 6 & !is.na(d_km) & d_km <= 300)
  if (!length(k)) return(data.table(event_id = e$event_id, ncei_id = NA_integer_))
  k <- k[which.min(dt_h[k])]
  data.table(event_id = e$event_id, ncei_id = ne$id[k], ncei_location = ne$locationName[k],
             ncei_max_height = ne$maxWaterHeight[k], dt_h = dt_h[k], dist_km = d_km[k])
}), fill = TRUE)
fwrite(match, file.path(proc, "ncei_events_matched.csv"))
message("PTWC events: ", nrow(pe), "; matched to an NCEI tsunami event: ", sum(!is.na(match$ncei_id)))

# ---- 2. runups ----------------------------------------------------------------------------
ids <- unique(na.omit(match$ncei_id))
ru <- rbindlist(lapply(ids, function(id) get_pages("runups", paste0("tsunamiEventId=", id), paste0("runups_", id))),
                fill = TRUE)
ru <- ru[!(typeMeasurementId %in% 3) & !(doubtful %in% "y") & !is.na(latitude) & !is.na(longitude) & !is.na(runupHt)]
ru <- ru[, .(ncei_id = tsunamiEventId, runup_id = id, country, area, location = locationName,
             lat = latitude, lon = longitude, height_m = runupHt, type = typeMeasurementId,
             dist_source_km = distFromSource)]

# ---- 3. region and basin ------------------------------------------------------------------
geo <- load_geo(raw, fetch)
ru <- cbind(ru, locate(ru, geo))
ru <- merge(ru, match[!is.na(ncei_id), .(ncei_id, event_id)], by = "ncei_id", allow.cartesian = TRUE)
setorder(ru, event_id, region, -height_m)
fwrite(ru, file.path(proc, "ncei_runups.csv"))
message("Runup records kept: ", nrow(ru), "; in a PTWC region: ", sum(!is.na(ru$region)),
        "; types: ", paste(names(table(ru$type)), table(ru$type), sep = "=", collapse = ", "))
