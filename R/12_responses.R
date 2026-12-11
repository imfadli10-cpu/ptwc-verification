# 12_responses.R
# What did the threat forecasts lead to in practice, and what does the sampling-corrected
# false alarm ratio imply for those decisions?
#
# Input: data/processed/verification.csv (the 104 event x region pairs with a first forecast
#   >= 0.3 m) and data/review/response_review.csv (documentary review: one row per documented
#   public action, with source; pairs without any record are coded "not_found", regions
#   without a permanent civilian population "uninhabited").
#
# 1. Each documented action is placed on an ordinal scale and each pair takes its highest level:
#      3 evacuation ordered or called by an authority
#      2 coastal or marine restriction (stay off beaches or out of the water, port condition,
#        ban on sailing, move away from the coast)
#      1 warning or precaution message only
#      0 no public action documented (including an explicit national "no threat")
#    Self-evacuation without an official order is recorded separately, as is an explicit
#    national decision not to alert.
# 2. Each region is classified by the warning chain it relies on: its own national tsunami
#    warning service issuing threat levels for its coast; U.S. jurisdictions, for which PTWC
#    itself issues the domestic warnings; or the PTWC international product (with the national
#    disaster office deciding on action).
# 3. For each pair, the probability that the threat was not real is the posterior under the
#    sampling model of 06_rq3_sampling_correction.R: 0 when a tide gauge recorded >= 0.3 m;
#    (1 - pi) / (1 - pi (1 - q(n))) when n gauges all recorded < 0.3 m; and the prior 1 - pi
#    when no gauge recorded the event; pi by forecast class (0.3-1 m, >= 1 m). Summing over
#    the pairs with a given action gives the expected number of those actions taken for a
#    threat that did not materialise. Uncertainty: 10,000 bootstrap resamples of events of the
#    verification pairs and of the sampling pairs, as in 06 (the documented actions are fixed).
#
# Output: output/tables/resp_pairs.csv, resp_levels.csv, resp_outcome.csv, resp_expected.csv

suppressPackageStartupMessages(library(data.table))

root <- getwd()
if (!dir.exists(file.path(root, "data"))) stop("Run from the project root folder")
proc <- file.path(root, "data", "processed")
tab_dir <- file.path(root, "output", "tables"); dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)
source(file.path(root, "R", "functions_correction.R"))
B <- 10000L
set.seed(20261211)

rv <- fread(file.path(root, "data", "review", "response_review.csv"))
vt <- fread(file.path(proc, "verification.csv"))
tp <- vt[!is.na(fc_first) & fc_first >= 1,
         .(event_id, date = as.IDate(substr(origin, 1, 10)), magnitude, location, region, fc_first, obs_tg)]
ru <- fread(file.path(proc, "ncei_runups.csv"))

# ---- 1. action level per pair ----------------------------------------------------------------
lev_of <- c(evacuation_order = 3, evacuation_order_cancelled = 3, evacuation_warning = 3,
            marine_ban = 2, port_closure_advisory = 2, marine_advice = 2, beach_marine_advice = 2,
            coast_avoidance = 2, evacuation_advice = 2,
            warning_issued = 1, precaution_advice = 1,
            not_found = 0, no_national_alert = 0, no_official_action_reported = 0, warning_cancelled = 0,
            self_evacuation = 0, voluntary_evacuation_local = 0)
unk <- setdiff(unique(rv$action), c(names(lev_of), "uninhabited"))
if (length(unk)) stop("Uncoded actions: ", paste(unk, collapse = ", "))
rv <- rv[paste(event_id, region) %in% tp[, paste(event_id, region)]]
pr <- rv[, .(uninhabited = any(action == "uninhabited"),
             level = if (all(action == "uninhabited")) NA_real_ else max(lev_of[action[action != "uninhabited"]]),
             self_evac = any(action %in% c("self_evacuation", "voluntary_evacuation_local")),
             national_no = any(action == "no_national_alert"),
             n_sources = sum(source_url != "")), by = .(event_id, region)]
d <- merge(tp, pr, by = c("event_id", "region"), all.x = TRUE)
if (anyNA(d$uninhabited)) stop("Threat pairs without a review record")
d[, fc_class := fifelse(fc_first >= 2, ">= 1 m", "0.3-1 m")]

# ---- 2. warning chain -------------------------------------------------------------------------
own <- c("JAPAN", "RUSSIA", "CHILE", "ANTARCTICA", "PERU", "ECUADOR", "MEXICO", "NEW ZEALAND", "PHILIPPINES",
         "INDONESIA", "TAIWAN", "CHINA", "DPR OF KOREA", "REPUBLIC OF KOREA", "FRENCH POLYNESIA", "AUSTRALIA")
us <- c("HAWAII", "GUAM", "NORTHERN MARIANAS", "AMERICAN SAMOA", "MIDWAY ISLAND", "WAKE ISLAND",
        "JOHNSTON ATOLL", "PALMYRA ISLAND", "NORTHWESTERN HAWAIIAN ISLANDS")
d[, chain := fcase(region %in% own, "National warning centre", region %in% us, "U.S. (PTWC domestic)",
                   default = "PTWC international product")]

# ---- 3. probability that each threat was not real -------------------------------------------
smp <- build_sampling(vt, ru)
d <- merge(d, smp$ng, by = c("event_id", "region"), all.x = TRUE)
d[, obs_cat := vt[d, on = .(event_id, region), obs_cat_tg]]
d[, status := fcase(!is.na(obs_cat) & obs_cat >= 1, "observed >= 0.3 m",
                    !is.na(obs_cat), "observed < 0.3 m", default = "no gauge record")]
d[is.na(n_gauges), n_gauges := 0L]
dv <- d[status != "no gauge record", .(event_id, region, fc_class, n_gauges, hit = as.integer(status == "observed >= 0.3 m"))]

p_false <- function(pi_cl, q) {
  pi <- pi_cl[d$fc_class]
  qn <- q_at(q, pmax(d$n_gauges, 1L))
  fifelse(d$status == "observed >= 0.3 m", 0,
          fifelse(d$status == "observed < 0.3 m", (1 - pi) / (1 - pi * (1 - qn)), 1 - pi))
}
q_hat <- q_of(smp$qmat, seq_len(nrow(smp$sp)))
pi_hat <- estimate(dv, q_hat)
d[, p_false := p_false(pi_hat, q_hat)]

inh <- d[uninhabited == FALSE]
sets <- list(
  `Evacuation ordered` = function(x) x$level == 3,
  `Restriction or evacuation` = function(x) x$level >= 2,
  `Any public action` = function(x) x$level >= 1,
  `No public action` = function(x) x$level == 0)
expected <- function(pf) sapply(sets, function(f) { s <- f(inh); sum(pf[d$uninhabited == FALSE][s]) })
e_hat <- expected(d$p_false)

ev <- sort(unique(dv$event_id)); idx <- split(seq_len(nrow(dv)), factor(dv$event_id, levels = ev))
sev <- sort(unique(smp$sp$event_id)); sidx <- split(seq_len(nrow(smp$sp)), factor(smp$sp$event_id, levels = sev))
bs <- matrix(NA_real_, B, length(sets), dimnames = list(NULL, names(sets)))
bsp <- matrix(NA_real_, B, nrow(d))
for (r in seq_len(B)) {
  rows <- unlist(idx[sample.int(length(ev), replace = TRUE)], use.names = FALSE)
  srows <- unlist(sidx[sample.int(length(sev), replace = TRUE)], use.names = FALSE)
  qb <- q_of(smp$qmat, srows)
  pib <- estimate(dv[rows], qb)
  pib[is.na(pib)] <- pib["all"]                 # a resample without pairs of one class
  pf <- p_false(pib, qb)
  bsp[r, ] <- pf
  bs[r, ] <- expected(pf)
}
d[, `:=`(p_false_lo95 = apply(bsp, 2, quantile, 0.025), p_false_hi95 = apply(bsp, 2, quantile, 0.975))]

# ---- tables ----------------------------------------------------------------------------------
lev_lab <- c("0" = "No public action", "1" = "Warning only", "2" = "Coastal or marine restriction", "3" = "Evacuation ordered")
inh <- d[uninhabited == FALSE]
levels_tab <- rbind(
  inh[, .(group = "All", n = .N), by = .(fc_class, level)],
  inh[, .(n = .N), by = .(group = chain, fc_class, level)])
levels_tab[, share := n / sum(n), by = .(group, fc_class)]
levels_tab[, level_label := lev_lab[as.character(level)]]
setorder(levels_tab, group, fc_class, level)

outcome_tab <- inh[, .(n = .N, evacuated = sum(level == 3), restricted_or_evacuated = sum(level >= 2),
                       any_action = sum(level >= 1), self_evacuation = sum(self_evac),
                       national_no_alert = sum(national_no)), by = .(fc_class, status)]
setorder(outcome_tab, fc_class, status)

exp_tab <- data.table(action = names(sets), n_pairs = sapply(sets, function(f) sum(f(inh))),
                      expected_not_real = e_hat,
                      lo95 = apply(bs, 2, quantile, 0.025), hi95 = apply(bs, 2, quantile, 0.975))
exp_tab[, share_not_real := expected_not_real / n_pairs]
exp_tab[, `:=`(share_lo95 = lo95 / n_pairs, share_hi95 = hi95 / n_pairs)]

pairs_out <- d[, .(event_id, date, magnitude, location, region, fc_first, fc_class, chain, uninhabited, level,
                   self_evac, national_no, status, n_gauges, obs_tg, p_false, p_false_lo95, p_false_hi95, n_sources)]
setorder(pairs_out, date, region)
fwrite(pairs_out, file.path(tab_dir, "resp_pairs.csv"))
fwrite(levels_tab, file.path(tab_dir, "resp_levels.csv"))
fwrite(outcome_tab, file.path(tab_dir, "resp_outcome.csv"))
fwrite(exp_tab, file.path(tab_dir, "resp_expected.csv"))

message("Threat pairs: ", nrow(d), " (", uniqueN(d$event_id), " events), inhabited: ", nrow(inh),
        "; pi: ", paste(names(pi_hat), round(pi_hat, 3), collapse = ", "))
print(inh[, .N, by = .(fc_class, level)][order(fc_class, level)], row.names = FALSE)
print(inh[, .N, by = .(chain, level)][order(chain, level)], row.names = FALSE)
print(outcome_tab, row.names = FALSE)
print(exp_tab[, lapply(.SD, function(x) if (is.numeric(x)) round(x, 2) else x)], row.names = FALSE)
