# 07_rq4_sensitivity.R
# RQ4: Are the RQ1 results robust to the choice of observations, to the two events that
# contribute most pairs and false alarms, and to the period?
#
# First-message forecasts are verified with:
#   observations: NCEI tide gauges (main), all NCEI records including post-event surveys
#     and eyewitness accounts, and the tide-gauge observations reported in the PTWC
#     messages;
#   event sets: all events, without the 2021 Kermadec Islands event, without the 2025
#     Kamchatka event, without both;
#   periods: 2017-2020 and 2021-2025.
# For each version: hit rate, false alarm ratio and frequency bias at 0.3 m, multi-category
# Heidke skill score, fractions over- and under-forecast, with 95% intervals from 10,000
# event-bootstrap resamples. In addition, leave-one-event-out ranges for the main version.
#
# Outputs: output/tables/rq4_sensitivity.csv, output/tables/rq4_leave_one_event_out.csv

suppressPackageStartupMessages(library(data.table))

root <- getwd()
if (!dir.exists(file.path(root, "data"))) stop("Run from the project root folder")
proc <- file.path(root, "data", "processed")
tab_dir <- file.path(root, "output", "tables"); dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)
source(file.path(root, "R", "functions_scores.R"))
B <- 10000L
set.seed(20261202)

vt <- fread(file.path(proc, "verification.csv"))
kermadec <- "2021_03_04_21063003"; kamchatka <- "2025_07_29_25210002"
stopifnot(grepl("KERMADEC", vt[event_id == kermadec, location[1]]),
          grepl("KAMCHATKA", vt[event_id == kamchatka, location[1]]))
vt[, year := as.integer(substr(event_id, 1, 4))]
keep <- c("multi_hss", "multi_over", "multi_under", "thr03_pod", "thr03_far", "thr03_bias")

counts <- function(d) {
  ev <- sort(unique(d$event_id))
  arr <- array(0, c(4, 4, length(ev)))
  for (k in seq_along(ev)) {
    x <- d[event_id == ev[k]]
    arr[, , k] <- table(factor(x$f, 0:3), factor(x$o, 0:3))
  }
  arr
}
version <- function(obs_col, subset_expr, label_obs, label_set) {
  d <- vt[!is.na(fc_first) & !is.na(get(obs_col))][eval(subset_expr), .(event_id, f = fc_first, o = get(obs_col))]
  arr <- counts(d)
  est <- all_scores(apply(arr, 1:2, sum))[keep]
  bs <- t(replicate(B, {
    w <- tabulate(sample.int(dim(arr)[3], replace = TRUE), dim(arr)[3])
    all_scores(apply(sweep(arr, 3, w, `*`), 1:2, sum))[keep]
  }))
  data.table(observations = label_obs, events = label_set, score = keep, estimate = est,
             lo95 = apply(bs, 2, quantile, 0.025, na.rm = TRUE), hi95 = apply(bs, 2, quantile, 0.975, na.rm = TRUE),
             n_pairs = nrow(d), n_events = uniqueN(d$event_id))
}

obs_versions <- c(obs_cat_tg = "NCEI tide gauges", obs_cat_all = "NCEI all records", obs_cat_ptwc = "PTWC-reported gauges")
set_versions <- list("all events" = quote(TRUE),
                     "without Kermadec 2021" = quote(event_id != kermadec),
                     "without Kamchatka 2025" = quote(event_id != kamchatka),
                     "without both" = quote(!event_id %in% c(kermadec, kamchatka)),
                     "2017-2020" = quote(year <= 2020),
                     "2021-2025" = quote(year >= 2021))
res <- rbindlist(c(
  lapply(names(obs_versions), function(o) version(o, quote(TRUE), obs_versions[[o]], "all events")),
  lapply(names(set_versions)[-1], function(s) version("obs_cat_tg", set_versions[[s]], obs_versions[["obs_cat_tg"]], s))))
fwrite(res, file.path(tab_dir, "rq4_sensitivity.csv"))

# leave-one-event-out, main version
d <- vt[!is.na(fc_first) & !is.na(obs_cat_tg), .(event_id, f = fc_first, o = obs_cat_tg)]
arr <- counts(d); ev <- sort(unique(d$event_id))
loo <- rbindlist(lapply(seq_along(ev), function(k)
  data.table(left_out = ev[k], score = keep, estimate = all_scores(apply(arr[, , -k, drop = FALSE], 1:2, sum))[keep])))
loo_sum <- loo[, .(min = min(estimate, na.rm = TRUE), max = max(estimate, na.rm = TRUE),
                   left_out_at_min = left_out[which.min(estimate)], left_out_at_max = left_out[which.max(estimate)]), by = score]
fwrite(loo_sum, file.path(tab_dir, "rq4_leave_one_event_out.csv"))

w <- dcast(res[, .(observations, events, n_pairs, n_events, score, estimate = round(estimate, 2))],
           observations + events + n_pairs + n_events ~ score, value.var = "estimate")
print(w[, c("observations", "events", "n_pairs", "n_events", keep), with = FALSE], row.names = FALSE)
print(res[score %in% c("thr03_far", "multi_hss"), .(observations, events, score, est = round(estimate, 2),
                                                     lo95 = round(lo95, 2), hi95 = round(hi95, 2))], row.names = FALSE)
print(loo_sum[, .(score, min = round(min, 3), max = round(max, 3), left_out_at_min, left_out_at_max)], row.names = FALSE)
