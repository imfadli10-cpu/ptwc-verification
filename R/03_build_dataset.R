# 03_build_dataset.R
# Build the verification table: one row per PTWC event x forecast region, with
#   - the forecast threat category in the first message that contains a threat
#     forecast, and in the last message with a forecast for that region;
#   - the observed maximum tsunami height in the region from NCEI tide-gauge records
#     (main outcome), from all NCEI records including surveys and eyewitness
#     accounts (sensitivity), and from the gauge observations reported in the PTWC
#     messages (sensitivity);
#   - event and region characteristics.
# Volcanic events without earthquake parameters (2022 Hunga Tonga-Hunga Ha'apai) are
# excluded because PTWC did not issue an earthquake-based threat forecast for them.
#
# Output: data/processed/verification.csv

suppressPackageStartupMessages(library(data.table))

root <- getwd()
if (!dir.exists(file.path(root, "data"))) stop("Run from the project root folder")
raw <- file.path(root, "data", "raw")
proc <- file.path(root, "data", "processed")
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
source(file.path(root, "R", "functions_regions.R"))

msgs <- fread(file.path(proc, "messages.csv"))
fc <- fread(file.path(proc, "forecasts.csv"))
obs <- fread(file.path(proc, "observations.csv"))
ru <- fread(file.path(proc, "ncei_runups.csv"))
match <- fread(file.path(proc, "ncei_events_matched.csv"))

to_cat <- function(h) findInterval(h, c(0.3, 1, 3))      # 0: <0.3, 1: 0.3-1, 2: 1-3, 3: >3 m

# ---- events -------------------------------------------------------------------------------
ev <- msgs[, .(product = product[1], magnitude = magnitude[!is.na(magnitude)][1],
               depth_km = depth_km[!is.na(depth_km)][1],
               eq_lat = eq_lat[!is.na(eq_lat)][1], eq_lon = eq_lon[!is.na(eq_lon)][1],
               origin = origin_time_utc[!is.na(origin_time_utc)][1],
               n_messages = .N, location = location[!is.na(location) & location != ""][1]), by = event_id]
ev[, volcanic := is.na(magnitude)]
ev <- merge(ev, match[, .(event_id, ncei_id)], by = "event_id", all.x = TRUE)
ev[, basin := fifelse(product == "WECA41", "atlantic_caribbean", "pacific")]

# ---- forecasts: first and last message with a forecast for the region ----------------------
fc <- merge(fc, msgs[, .(event_id, msg_number, issue_time_utc, lag_min)], by = c("event_id", "msg_number"))
first_msg <- fc[, .(first_msg = min(msg_number)), by = event_id]
fc1 <- merge(fc, first_msg, by = "event_id")[msg_number == first_msg,
                                              .(event_id, region = country, fc_first = category, lag_first_min = lag_min)]
fcl <- fc[order(msg_number), .SD[.N], by = .(event_id, country)][, .(event_id, region = country, fc_last = category,
                                                                     msg_last = msg_number, lag_last_min = lag_min)]
# regions are included if they appear in any forecast of the event; regions added after
# the first forecast have no first-message category
vt <- merge(fcl, fc1, by = c("event_id", "region"), all.x = TRUE)

# ---- observations ---------------------------------------------------------------------------
ru <- merge(ru, ev[, .(event_id, ev_basin = basin)], by = "event_id")
ru <- ru[!is.na(region) & (basin == ev_basin | basin == "southern")]
o_tg <- ru[type == 2, .(obs_tg = max(height_m), n_tg = .N, dist_tg_km = min(dist_source_km, na.rm = TRUE)),
           by = .(event_id, region)]
o_all <- ru[, .(obs_all = max(height_m), n_all = .N), by = .(event_id, region)]

geo <- load_geo(raw, fetch)
og <- obs[!grepl("^DART", gauge)]
og <- unique(og[order(-height_m)], by = c("event_id", "gauge"))
og <- cbind(og, locate(og, geo))
og <- merge(og, ev[, .(event_id, ev_basin = basin)], by = "event_id")
og <- og[!is.na(region) & (basin == ev_basin | basin == "southern")]
o_ptwc <- og[, .(obs_ptwc = max(height_m), n_ptwc = .N), by = .(event_id, region)]

vt <- Reduce(function(a, b) merge(a, b, by = c("event_id", "region"), all.x = TRUE), list(vt, o_tg, o_all, o_ptwc))
vt <- merge(vt, ev, by = "event_id")
vt <- vt[volcanic == FALSE]
vt[, `:=`(obs_cat_tg = to_cat(obs_tg), obs_cat_all = to_cat(obs_all), obs_cat_ptwc = to_cat(obs_ptwc))]

# region characteristics: atoll and reef-fringed regions named in the PTWC caveat
atolls <- c("KIRIBATI", "MARSHALL ISLANDS", "TUVALU", "TOKELAU", "WAKE ISLAND", "JOHNSTON ATOLL",
            "PALMYRA ISLAND", "MIDWAY ISLAND", "HOWLAND AND BAKER", "JARVIS ISLAND", "NORTHWESTERN HAWAIIAN ISLANDS",
            "COOK ISLANDS", "NAURU", "NIUE")
vt[, atoll_region := region %in% atolls]
vt[, has_ncei_event := !is.na(ncei_id)]
setorder(vt, event_id, region)
fwrite(vt, file.path(proc, "verification.csv"))

message("Events: ", uniqueN(vt$event_id), "; event-region pairs: ", nrow(vt),
        "; with first-message forecast: ", sum(!is.na(vt$fc_first)),
        "; with tide-gauge observation: ", sum(!is.na(vt$obs_tg)),
        "; with any NCEI observation: ", sum(!is.na(vt$obs_all)),
        "; with PTWC-reported observation: ", sum(!is.na(vt$obs_ptwc)))
