# 01_get_bulletins.R
# Download and parse the tsunami threat messages issued by the Pacific Tsunami
# Warning Center (PTWC) to national authorities, 2017-2025:
#   WEPA40  Tsunami Threat Message for the non-U.S. Pacific
#   WECA41  Tsunami Threat Message for the non-U.S. Caribbean
# Source: https://www.tsunami.gov (public archive of previous events).
#
# Outputs (data/processed):
#   messages.csv      one row per message: event, number, issue time, final flag,
#                     earthquake parameters as stated in the message
#   forecasts.csv     one row per message x country: forecast threat category
#                     (0 = < 0.3 m, 1 = 0.3-1 m, 2 = 1-3 m, 3 = > 3 m)
#   observations.csv  one row per message x gauge: observed maximum tsunami height
#                     reported in the message

suppressPackageStartupMessages(library(data.table))

root <- getwd()
if (!dir.exists(file.path(root, "data"))) stop("Run from the project root folder")
raw_dir <- file.path(root, "data", "raw", "bulletins")
dir.create(raw_dir, recursive = TRUE, showWarnings = FALSE)
proc <- file.path(root, "data", "processed")

base <- "https://www.tsunami.gov"
start_date <- "2017-01-01"; end_date <- "2025-12-31"
products <- c("WEPA40", "WECA41")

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

# ---- 1. list of messages ---------------------------------------------------------
# The archive search is not fully reliable: identical date ranges can return the
# cached result of an earlier query for another product, and some ranges return an
# empty page. Events are therefore collected from the union of several queries
# (yearly and multi-year, per product and for all products), and the messages of
# each event are then retrieved by probing message numbers 1, 2, ... until three
# consecutive numbers do not exist.
years <- as.integer(substr(start_date, 1, 4)):as.integer(substr(end_date, 1, 4))
query <- function(tag, from, to, prod = NULL) {
  q <- sprintf("%s/php/prevEventresults.php?twc=PHEB&start_date=%s&end_date=%s&bulletin_count=&Submit=Submit",
               base, from, to)
  if (!is.null(prod)) q <- paste0(q, "&products%5B%5D=", prod)
  dest <- file.path(raw_dir, sprintf("index_%s.html", tag))
  if (!fetch(q, dest)) return(character(0))
  html <- paste(readLines(dest, warn = FALSE), collapse = "\n")
  unique(regmatches(html, gregexpr("events/PHEB/[0-9]{4}/[0-9]{2}/[0-9]{2}/[^/\"]+/", html))[[1]])
}
ev_dirs <- unique(c(
  unlist(lapply(products, function(p) unlist(lapply(years, function(y)
    query(sprintf("%s_%d", p, y), sprintf("%d-01-01", y), sprintf("%d-12-31", y), p))))),
  unlist(lapply(products, function(p) query(sprintf("%s_all", p), "2014-10-01", end_date, p))),
  unlist(lapply(years, function(y) query(sprintf("any_%d", y), sprintf("%d-01-01", y), sprintf("%d-12-31", y))))))
ev_dirs <- ev_dirs[as.integer(substr(ev_dirs, 13, 16)) %in% years]
# message numbers listed in any index page (the numbering of a product need not start at 1)
idx_html <- paste(unlist(lapply(list.files(raw_dir, "^index_.*\\.html$", full.names = TRUE),
                                readLines, warn = FALSE)), collapse = "\n")
listed <- unique(regmatches(idx_html, gregexpr("events/PHEB/[0-9]{4}/[0-9]{2}/[0-9]{2}/[^/\"]+/[0-9]+/(WEPA40|WECA41)/", idx_html))[[1]])
listed_dt <- data.table(dir = sub("[0-9]+/[A-Z0-9]+/$", "", listed),
                        n = as.integer(sub(".*/([0-9]+)/[A-Z0-9]+/$", "\\1", listed)),
                        prod = sub(".*/([A-Z0-9]+)/$", "\\1", listed))
message("Candidate event directories: ", length(ev_dirs))

exists_url <- function(u) {
  h <- tryCatch(curlGetHeaders(u), error = function(e) NULL)
  !is.null(h) && attr(h, "status") == 200
}
files <- unlist(lapply(ev_dirs, function(d) unlist(lapply(products, function(p) {
  got <- character(0); miss <- 0L; n <- 0L
  n_listed <- max(c(0L, listed_dt[dir == d & prod == p, n]))
  while (miss < 3L || n < n_listed) {
    n <- n + 1L
    u <- sprintf("%s/%s%d/%s/%s.txt", base, d, n, p, p)
    dest <- file.path(raw_dir, gsub("/", "_", sub("^events/", "", sprintf("%s%d/%s/%s.txt", d, n, p, p))))
    if (file.exists(dest) && file.size(dest) > 0) { got <- c(got, dest); miss <- 0L; next }
    if (exists_url(u) && fetch(u, dest)) { got <- c(got, dest); miss <- 0L } else miss <- miss + 1L
  }
  got
}))))
message("Messages retrieved: ", length(files))

# ---- 2. parsers ------------------------------------------------------------------------
cat_keys <- c("MORE THAN 3 METERS" = 3L, "1 TO 3 METERS" = 2L,
              "0.3 TO 1 METERS" = 1L, "LESS THAN 0.3 METERS" = 0L)

squash <- function(x) gsub("\\s+", " ", x)

parse_forecast <- function(txt) {
  if (!grepl("TSUNAMI THREAT FORECAST", txt, fixed = TRUE)) return(NULL)
  sec <- strsplit(txt, "TSUNAMI THREAT FORECAST", fixed = TRUE)[[1]][2]
  sec <- strsplit(sec, "\n[A-Z][A-Z ]+\n-{5,}", perl = TRUE)[[1]][1]      # up to the next section
  bullets <- strsplit(sec, "\n\\s*\\*\\s+", perl = TRUE)[[1]]
  out <- list()
  for (b in bullets) {
    b <- squash(b)
    hit <- names(cat_keys)[vapply(names(cat_keys), grepl, logical(1), x = b, fixed = TRUE)]
    if (!length(hit) || !grepl("COASTS? OF", b)) next
    lst <- sub("^.*?COASTS? OF ", "", b, perl = TRUE)
    lst <- gsub("\\.\\.\\.", "|", lst)                 # list separator
    lst <- sub("\\..*$", "", lst)                         # the list ends at the first full stop
    lst <- sub(" BASED ON .*$", "", lst)                  # occasional missing full stop before the next sentence
    parts <- trimws(strsplit(lst, "|", fixed = TRUE)[[1]])
    parts <- sub("^AND ", "", parts)
    parts <- parts[nzchar(parts)]
    out[[length(out) + 1]] <- data.table(country = parts, category = cat_keys[[hit[1]]])
  }
  if (!length(out)) return(NULL)
  rbindlist(out)
}

parse_obs <- function(txt) {
  if (!grepl("TSUNAMI OBSERVATIONS", txt, fixed = TRUE)) return(NULL)
  sec <- strsplit(txt, "TSUNAMI OBSERVATIONS", fixed = TRUE)[[1]][2]
  ln <- strsplit(sec, "\n")[[1]]
  rx <- "^\\s{2,}(.{3,22}?)\\s+([0-9.]+)([NS])\\s+([0-9.]+)([EW])\\s+([0-9]{4})\\s+([0-9.]+)M\\s*/\\s*([0-9.]+)FT\\s+([0-9]+)"
  m <- regmatches(ln, regexec(rx, ln))
  m <- m[lengths(m) > 0]
  if (!length(m)) return(NULL)
  rbindlist(lapply(m, function(z) data.table(
    gauge = trimws(z[2]),
    lat = as.numeric(z[3]) * ifelse(z[4] == "N", 1, -1),
    lon = as.numeric(z[5]) * ifelse(z[6] == "E", 1, -1),
    time_hhmm = z[7], height_m = as.numeric(z[8]), period_min = as.integer(z[10]))))
}

parse_header <- function(txt, f) {
  g <- function(rx) { m <- regmatches(txt, regexec(rx, txt))[[1]]; if (length(m)) m[2] else NA_character_ }
  key <- sub("\\.txt$", "", basename(f))
  parts <- strsplit(key, "_")[[1]]                 # PHEB_YYYY_MM_DD_eventid_number_PRODUCT_PRODUCT
  lat <- regmatches(txt, regexec("COORDINATES\\s+([0-9.]+)\\s+(NORTH|SOUTH)\\s+([0-9.]+)\\s+(EAST|WEST)", txt))[[1]]
  data.table(
    product = parts[7], event_id = paste(parts[2], parts[3], parts[4], parts[5], sep = "_"),
    msg_number = as.integer(parts[6]),
    issue_time_raw = g("\n([0-9]{4} UTC [A-Z]{3} [A-Z]{3} +[0-9]{1,2} [0-9]{4})\n"),
    final = grepl("FINAL TSUNAMI THREAT MESSAGE", txt, fixed = TRUE),
    unchanged = grepl("TSUNAMI FORECAST IS UNCHANGED", txt, fixed = TRUE),
    has_forecast = grepl("TSUNAMI THREAT FORECAST", txt, fixed = TRUE),
    magnitude = as.numeric(g("MAGNITUDE\\s+([0-9.]+)")),
    origin_raw = g("ORIGIN TIME\\s+([0-9]{4} UTC [A-Z]{3} +[0-9]{1,2} [0-9]{4})"),
    eq_lat = if (length(lat)) as.numeric(lat[2]) * ifelse(lat[3] == "NORTH", 1, -1) else NA_real_,
    eq_lon = if (length(lat)) as.numeric(lat[4]) * ifelse(lat[5] == "EAST", 1, -1) else NA_real_,
    depth_km = as.numeric(g("DEPTH\\s+([0-9.]+) KM")),
    location = trimws(g("LOCATION\\s+([^\n]+)")),
    file = basename(f))
}

# PTWC occasionally omits the "..." separator at a line break ("COLOMBIA COSTA
# RICA"); such strings are split into two names that occur on their own elsewhere.
split_joined <- function(fc) {
  known <- names(which(table(fc$country) >= 1))
  fix <- function(x) {
    w <- strsplit(x, " ")[[1]]
    for (k in seq_len(length(w) - 1)) {
      a <- paste(w[1:k], collapse = " ")
      b <- sub("^AND ", "", paste(w[(k + 1):length(w)], collapse = " "))
      if (a %in% known && b %in% known) return(c(a, b))
    }
    x
  }
  rbindlist(lapply(seq_len(nrow(fc)), function(i) {
    nm <- fix(fc$country[i])
    fc[rep(i, length(nm))][, country := nm]
  }))
}

# ---- 3. parse all messages ------------------------------------------------------------
msgs <- list(); fc <- list(); ob <- list()
for (f in files) {
  txt <- paste(readLines(f, warn = FALSE), collapse = "\n")
  h <- parse_header(txt, f)
  msgs[[length(msgs) + 1]] <- h
  p <- parse_forecast(txt)
  if (!is.null(p)) fc[[length(fc) + 1]] <- data.table(h[, .(product, event_id, msg_number)], p)
  o <- parse_obs(txt)
  if (!is.null(o)) ob[[length(ob) + 1]] <- data.table(h[, .(product, event_id, msg_number)], o)
}
msgs <- rbindlist(msgs); fc <- rbindlist(fc); ob <- rbindlist(ob)
fc <- split_joined(fc)

to_time <- function(x) as.POSIXct(x, format = "%H%M UTC %a %b %d %Y", tz = "UTC")
msgs[, issue_time_utc := to_time(gsub(" +", " ", issue_time_raw))]
msgs[, origin_time_utc := as.POSIXct(gsub(" +", " ", origin_raw), format = "%H%M UTC %b %d %Y", tz = "UTC")]
msgs[, lag_min := as.numeric(difftime(issue_time_utc, origin_time_utc, units = "mins"))]
setorder(msgs, event_id, msg_number)
setorder(fc, event_id, msg_number, country)
setorder(ob, event_id, msg_number, gauge)

fwrite(msgs, file.path(proc, "messages.csv"))
fwrite(fc, file.path(proc, "forecasts.csv"))
fwrite(ob, file.path(proc, "observations.csv"))
message("Events: ", uniqueN(msgs$event_id), "; messages: ", nrow(msgs),
        "; country forecasts: ", nrow(fc), "; gauge observations: ", nrow(ob))
