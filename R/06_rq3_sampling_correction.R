# 06_rq3_sampling_correction.R
# RQ3: How over-forecast are the PTWC threats once the sparse sampling of the coast by
# tide gauges is taken into account?
#
# A threat forecast (>= 0.3 m) refers to the maximum height along the coast of a region,
# but the observed regional maximum is the largest value among the n tide gauges that
# recorded the event. A real threat is recorded as below 0.3 m with probability q(n).
#
# 1. q(k), k = 1..K, is estimated exactly (hypergeometric) from event x region pairs with
#    at least 5 distinct gauges and a regional maximum >= 0.3 m: the probability that k
#    randomly chosen gauges all stay below 0.3 m, averaged over pairs with at least k
#    gauges, made non-increasing in k (cumulative minimum) because the pairs averaged
#    change with k. For k beyond the largest number available, q(k) = 0.
# 2. For threat pairs with n_i distinct gauges, P(recorded hit) = pi * (1 - q(n_i)), where
#    pi is the probability that the threat was real. pi is estimated by maximum likelihood,
#    overall and by forecast category (0.3-1 m, >= 1 m). The sampling-corrected false
#    alarm ratio is 1 - pi; the uncorrected ratio (q = 0) is an upper bound.
# 3. Uncertainty: 10,000 bootstrap resamples that resample events of the verification pairs
#    and, independently, events of the sampling pairs (so both sources are propagated).
# Sensitivity: q(n) halved, for the case that single gauges on small islands represent
#    their coast better than a random gauge on a long coastline.
#
# Output: output/tables/rq3_correction.csv, output/tables/rq3_q.csv

suppressPackageStartupMessages(library(data.table))

root <- getwd()
if (!dir.exists(file.path(root, "data"))) stop("Run from the project root folder")
proc <- file.path(root, "data", "processed")
tab_dir <- file.path(root, "output", "tables"); dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)
B <- 10000L
set.seed(20261201)

vt <- fread(file.path(proc, "verification.csv"))
ru <- fread(file.path(proc, "ncei_runups.csv"))
ru <- ru[type == 2 & !is.na(region) & region != ""]
gauges <- ru[, .(h = max(height_m)), by = .(event_id, region, location)]          # one value per gauge
ng <- gauges[, .(n_gauges = .N), by = .(event_id, region)]

# ---- verification pairs (threat forecasts with tide-gauge data) -----------------------------
d <- merge(vt[!is.na(fc_first) & fc_first >= 1 & !is.na(obs_cat_tg),
              .(event_id, region, fc_first, hit = as.integer(obs_cat_tg >= 1))],
           ng, by = c("event_id", "region"))
d[, fc_class := fifelse(fc_first >= 2, ">= 1 m", "0.3-1 m")]

# ---- sampling pairs -------------------------------------------------------------------------
sp <- merge(gauges, vt[!is.na(fc_first), .(event_id, region)], by = c("event_id", "region"))
sp <- sp[, .(n_g = .N, m_below = sum(h < 0.3), hmax = max(h)), by = .(event_id, region)][n_g >= 5 & hmax >= 0.3]
K <- max(sp$n_g)
qmat <- sapply(seq_len(K), function(k) ifelse(sp$n_g >= k, choose(sp$m_below, k) / choose(sp$n_g, k), NA_real_))
q_of <- function(rows) {
  q <- colMeans(qmat[rows, , drop = FALSE], na.rm = TRUE)
  q[!is.finite(q)] <- 0
  cummin(q)                                   # q(k) cannot increase with k
}

# ---- maximum-likelihood pi ------------------------------------------------------------------
mle_pi <- function(hit, q) {
  if (!length(hit)) return(NA_real_)
  nll <- function(p) -sum(hit * log(p * (1 - q)) + (1 - hit) * log(1 - p * (1 - q)))
  optimize(nll, c(1e-9, 1 - 1e-9))$minimum
}
estimate <- function(dd, q, shrink = 1) {
  qi <- shrink * ifelse(dd$n_gauges <= length(q), q[pmin(dd$n_gauges, length(q))], 0)
  out <- c(all = mle_pi(dd$hit, qi))
  for (cl in c("0.3-1 m", ">= 1 m")) out[cl] <- mle_pi(dd$hit[dd$fc_class == cl], qi[dd$fc_class == cl])
  out
}

ev <- sort(unique(d$event_id)); idx <- split(seq_len(nrow(d)), factor(d$event_id, levels = ev))
sev <- sort(unique(sp$event_id)); sidx <- split(seq_len(nrow(sp)), factor(sp$event_id, levels = sev))
q_hat <- q_of(seq_len(nrow(sp)))
groups <- c("all", "0.3-1 m", ">= 1 m")
raw_far <- c(all = 1 - mean(d$hit), sapply(c("0.3-1 m", ">= 1 m"), function(cl) 1 - mean(d$hit[d$fc_class == cl])))
est <- rbind(uncorrected = raw_far, corrected = 1 - estimate(d, q_hat), corrected_half_q = 1 - estimate(d, q_hat, 0.5))

bs <- array(NA_real_, c(B, 3, 3))
for (r in seq_len(B)) {
  rows <- unlist(idx[sample.int(length(ev), replace = TRUE)], use.names = FALSE)
  srows <- unlist(sidx[sample.int(length(sev), replace = TRUE)], use.names = FALSE)
  db <- d[rows]; qb <- q_of(srows)
  bs[r, 1, ] <- c(1 - mean(db$hit), sapply(c("0.3-1 m", ">= 1 m"), function(cl) 1 - mean(db$hit[db$fc_class == cl])))
  bs[r, 2, ] <- 1 - estimate(db, qb)
  bs[r, 3, ] <- 1 - estimate(db, qb, 0.5)
}
res <- rbindlist(lapply(1:3, function(m) data.table(
  version = rownames(est)[m], forecast_class = groups, far = est[m, ],
  lo95 = apply(bs[, m, ], 2, quantile, 0.025, na.rm = TRUE),
  hi95 = apply(bs[, m, ], 2, quantile, 0.975, na.rm = TRUE),
  n_pairs = c(nrow(d), sum(d$fc_class == "0.3-1 m"), sum(d$fc_class == ">= 1 m")))))
res[, n_events := length(ev)]
fwrite(res, file.path(tab_dir, "rq3_correction.csv"))
qtab <- data.table(k_gauges = seq_len(K), q = q_hat, n_pairs_with_k = colSums(!is.na(qmat)))
fwrite(qtab, file.path(tab_dir, "rq3_q.csv"))

message("Threat pairs: ", nrow(d), " (", length(ev), " events); sampling pairs: ", nrow(sp),
        " (", length(sev), " events); gauges per threat pair: ", paste(names(table(d$n_gauges)), table(d$n_gauges), sep = ":", collapse = " "))
print(res[, .(version, forecast_class, far = round(far, 3), lo95 = round(lo95, 3), hi95 = round(hi95, 3), n_pairs)], row.names = FALSE)
print(qtab[1:min(10, K), .(k_gauges, q = round(q, 3), n_pairs_with_k)], row.names = FALSE)
