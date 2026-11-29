# 05_rq2_false_alarms.R
# RQ2: Why are so many PTWC threat forecasts not matched by tide-gauge observations?
#
# Unit: event x region pairs with a first-message threat forecast (>= 0.3 m) and at least
# one NCEI tide-gauge record in the region. Outcome: false alarm = regional maximum
# tide-gauge height < 0.3 m.
#
# A. False-alarm rates by number of tide gauges, forecast category, distance from the
#    source, magnitude and atoll regions, with 95% event-bootstrap intervals.
# B. Logistic regression of false alarms on log2(number of gauges), forecast category
#    (>= 1 m), magnitude and log10(distance of the nearest gauge from the source), fitted
#    with mean bias reduction (brglm2) because of small samples; 95% intervals from
#    10,000 event-cluster bootstrap resamples. Sensitivity: random-intercept model per
#    event (lme4).
# C. Gauge sampling. A regional maximum is observed only at the gauges that exist. For
#    event x region pairs with at least 5 distinct tide gauges and a regional maximum
#    >= 0.3 m, the exact probability that the maximum of k randomly chosen gauges
#    (k = 1..5) stays below 0.3 m is computed from the hypergeometric distribution,
#    i.e. how often a real threat would be recorded as a false alarm if only k gauges
#    had existed. Intervals from 10,000 event-bootstrap resamples.
#
# Outputs: output/tables/rq2_rates.csv, rq2_model.csv, rq2_model_glmer.csv, rq2_sampling.csv

suppressPackageStartupMessages({ library(data.table); library(brglm2); library(lme4) })

root <- getwd()
if (!dir.exists(file.path(root, "data"))) stop("Run from the project root folder")
proc <- file.path(root, "data", "processed")
tab_dir <- file.path(root, "output", "tables"); dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)
B <- 10000L
set.seed(20261130)

vt <- fread(file.path(proc, "verification.csv"))
d <- vt[!is.na(fc_first) & fc_first >= 1 & !is.na(obs_cat_tg)]
d[, `:=`(fa = as.integer(obs_cat_tg == 0), lg_ntg = log2(n_tg), fc_high = as.integer(fc_first >= 2),
         lg_dist = log10(dist_tg_km))]
ev <- sort(unique(d$event_id))
idx <- split(seq_len(nrow(d)), factor(d$event_id, levels = ev))
boot_rows <- replicate(B, unlist(idx[sample.int(length(ev), replace = TRUE)], use.names = FALSE), simplify = FALSE)

# ---- A. rates ----------------------------------------------------------------------------
d[, `:=`(g_ntg = cut(n_tg, c(0, 1, 3, Inf), labels = c("1 gauge", "2-3 gauges", ">3 gauges")),
         g_fc = fifelse(fc_first >= 2, ">= 1 m", "0.3-1 m"),
         g_dist = cut(dist_tg_km, c(0, 300, 1000, Inf), labels = c("<300 km", "300-1000 km", ">1000 km")),
         g_mag = cut(magnitude, c(0, 7.5, 7.9, Inf), labels = c("M < 7.5", "M 7.5-7.9", "M >= 8.0")),
         g_atoll = fifelse(atoll_region, "atoll region", "other region"))]
rate_of <- function(rows, var) {
  x <- d[rows]; x[, .(r = mean(fa)), keyby = var]
}
rates <- rbindlist(lapply(c("g_ntg", "g_fc", "g_dist", "g_mag", "g_atoll"), function(v) {
  est <- d[, .(n = .N, n_events = uniqueN(event_id), false_alarms = sum(fa), rate = mean(fa)), keyby = v]
  bs <- rbindlist(lapply(boot_rows, function(r) rate_of(r, v)))
  ci <- bs[, .(lo95 = quantile(r, 0.025), hi95 = quantile(r, 0.975)), keyby = v]
  out <- merge(est, ci, by = v); setnames(out, v, "level"); out[, variable := sub("^g_", "", v)]
  setcolorder(out, "variable")[]
}))
fwrite(rates, file.path(tab_dir, "rq2_rates.csv"))

# ---- B. model ----------------------------------------------------------------------------
fml <- fa ~ lg_ntg + fc_high + magnitude + lg_dist
fit_br <- function(x) coef(glm(fml, family = binomial, data = x, method = "brglmFit", type = "AS_mean"))
est <- fit_br(d)
bs <- t(vapply(boot_rows, function(r) {
  out <- tryCatch(suppressWarnings(fit_br(d[r])), error = function(e) rep(NA_real_, length(est)))
  if (length(out) != length(est)) rep(NA_real_, length(est)) else out
}, numeric(length(est))))
model <- data.table(term = names(est), log_odds = est, odds_ratio = exp(est),
                    or_lo95 = exp(apply(bs, 2, quantile, 0.025, na.rm = TRUE)),
                    or_hi95 = exp(apply(bs, 2, quantile, 0.975, na.rm = TRUE)),
                    p_boot = apply(bs, 2, function(b) { b <- b[is.finite(b)]; min(1, 2 * min(mean(b <= 0), mean(b >= 0))) }),
                    n_boot_ok = colSums(!is.na(bs)), n = nrow(d), n_events = length(ev))
fwrite(model, file.path(tab_dir, "rq2_model.csv"))

g <- glmer(update(fml, . ~ . + (1 | event_id)), family = binomial, data = d,
           control = glmerControl(optimizer = "bobyqa"))
ci_g <- suppressMessages(confint(g, method = "Wald", parm = "beta_"))
model_g <- data.table(term = names(fixef(g)), odds_ratio = exp(fixef(g)),
                      or_lo95 = exp(ci_g[, 1]), or_hi95 = exp(ci_g[, 2]),
                      event_sd = as.numeric(attr(VarCorr(g)$event_id, "stddev")))
fwrite(model_g, file.path(tab_dir, "rq2_model_glmer.csv"))

# ---- C. gauge sampling ----------------------------------------------------------------------
ru <- fread(file.path(proc, "ncei_runups.csv"))
ru <- ru[type == 2 & !is.na(region) & region != ""]
ru <- ru[, .(h = max(height_m)), by = .(event_id, region, location)]          # one value per gauge
keys <- vt[!is.na(fc_first), .(event_id, region)]
ru <- merge(ru, keys, by = c("event_id", "region"))
sp <- ru[, .(n_g = .N, m_below = sum(h < 0.3), hmax = max(h)), by = .(event_id, region)][n_g >= 5 & hmax >= 0.3]
ks <- 1:5
p_miss <- function(n, m, k) choose(m, k) / choose(n, k)                      # all k chosen gauges < 0.3 m
pm <- sapply(ks, function(k) p_miss(sp$n_g, sp$m_below, k))
sev <- sort(unique(sp$event_id)); sidx <- split(seq_len(nrow(sp)), factor(sp$event_id, levels = sev))
bsamp <- t(replicate(B, colMeans(pm[unlist(sidx[sample.int(length(sev), replace = TRUE)]), , drop = FALSE])))
sampling <- data.table(k_gauges = ks, p_recorded_as_false_alarm = colMeans(pm),
                       lo95 = apply(bsamp, 2, quantile, 0.025), hi95 = apply(bsamp, 2, quantile, 0.975),
                       n_pairs = nrow(sp), n_events = length(sev), median_gauges = median(sp$n_g))
fwrite(sampling, file.path(tab_dir, "rq2_sampling.csv"))

message("Pairs: ", nrow(d), " (", length(ev), " events), false alarms: ", sum(d$fa))
print(rates[, .(variable, level, n, false_alarms, rate = round(rate, 2), lo95 = round(lo95, 2), hi95 = round(hi95, 2))], row.names = FALSE)
print(model[, .(term, or = signif(odds_ratio, 3), lo = signif(or_lo95, 3), hi = signif(or_hi95, 3), p_boot, n_boot_ok)], row.names = FALSE)
print(model_g[, .(term, or = signif(odds_ratio, 3), lo = signif(or_lo95, 3), hi = signif(or_hi95, 3), event_sd = signif(event_sd, 3))], row.names = FALSE)
print(sampling[, lapply(.SD, function(z) if (is.numeric(z)) round(z, 3) else z)], row.names = FALSE)
