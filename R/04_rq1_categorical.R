# 04_rq1_categorical.R
# RQ1: How well do the PTWC threat categories match the observed maximum tsunami
# heights at tide gauges?
#
# Pairs: event x forecast region with a PTWC threat category and at least one NCEI
# tide-gauge record in the region (main outcome obs_cat_tg). The first forecast and the
# last forecast for the region are verified separately; the last forecast is also verified
# on the pairs that had a first forecast ("last_same_pairs"), for a like-for-like comparison.
#
# Categories: 0 = <0.3 m, 1 = 0.3-1 m, 2 = 1-3 m, 3 = >3 m. Because only two pairs
# observed more than 3 m, the multi-category scores use three classes (<0.3, 0.3-1, >=1 m);
# the full 4 x 4 tables are reported as counts.
#
# Scores
#   multi-category: proportion correct, Heidke skill score, Gerrity skill score
#     (Gerrity 1992), fraction of pairs over- and under-forecast, mean category error;
#   binary at 0.3 m (threat vs no threat) and 1 m: hit rate (POD), false alarm ratio,
#     critical success index, frequency bias, Peirce skill score, Heidke skill score.
# Uncertainty: 95% percentile intervals from 10,000 bootstrap resamples of events
# (all regions of a resampled event are kept together).
#
# Outputs: output/tables/rq1_contingency.csv, output/tables/rq1_scores.csv

suppressPackageStartupMessages(library(data.table))

root <- getwd()
if (!dir.exists(file.path(root, "data"))) stop("Run from the project root folder")
proc <- file.path(root, "data", "processed")
tab_dir <- file.path(root, "output", "tables"); dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)
B <- 10000L
set.seed(20261129)

vt <- fread(file.path(proc, "verification.csv"))

source(file.path(root, "R", "functions_scores.R"))

# ---- per-event 4 x 4 count arrays, then bootstrap over events -------------------------------
run <- function(fc_col, label, same_pairs = FALSE) {
  d <- vt[!is.na(get(fc_col)) & !is.na(obs_cat_tg) & (!same_pairs | !is.na(fc_first)),
         .(event_id, f = get(fc_col), o = obs_cat_tg)]
  ev <- sort(unique(d$event_id))
  arr <- array(0, c(4, 4, length(ev)))
  for (k in seq_along(ev)) {
    x <- d[event_id == ev[k]]
    arr[, , k] <- table(factor(x$f, 0:3), factor(x$o, 0:3))
  }
  n4 <- apply(arr, 1:2, sum)
  est <- all_scores(n4)
  boot <- matrix(NA_real_, B, length(est))
  for (r in seq_len(B)) {
    w <- tabulate(sample.int(length(ev), replace = TRUE), length(ev))
    boot[r, ] <- all_scores(apply(sweep(arr, 3, w, `*`), 1:2, sum))
  }
  ci <- apply(boot, 2, quantile, c(0.025, 0.975), na.rm = TRUE)
  scores <- data.table(forecast = label, score = names(est), estimate = unname(est),
                       lo95 = ci[1, ], hi95 = ci[2, ], n_boot_defined = colSums(!is.na(boot)),
                       n_pairs = nrow(d), n_events = length(ev))
  cont <- data.table(forecast = label, expand.grid(fc_cat = 0:3, obs_cat = 0:3))
  cont[, n := n4[cbind(fc_cat + 1, obs_cat + 1)]]
  list(scores = scores, cont = cont)
}

res <- list(run("fc_first", "first"), run("fc_last", "last"), run("fc_last", "last_same_pairs", same_pairs = TRUE))
scores <- rbindlist(lapply(res, `[[`, "scores"))
cont <- rbindlist(lapply(res, `[[`, "cont"))
fwrite(cont, file.path(tab_dir, "rq1_contingency.csv"))
fwrite(scores, file.path(tab_dir, "rq1_scores.csv"))

for (lab in c("first", "last", "last_same_pairs")) {
  message("\n== ", lab, " forecast: ", scores[forecast == lab, n_pairs[1]], " pairs, ",
          scores[forecast == lab, n_events[1]], " events")
  print(dcast(cont[forecast == lab], fc_cat ~ obs_cat, value.var = "n"))
  print(scores[forecast == lab, .(score, estimate = round(estimate, 3), lo95 = round(lo95, 3),
                                  hi95 = round(hi95, 3), n_boot_defined)], row.names = FALSE)
}
