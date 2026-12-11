# functions_correction.R
# Sampling correction for tide-gauge verification (used by 06_rq3_sampling_correction.R and
# 12_responses.R). See 06_rq3_sampling_correction.R for the method.

# Gauge-level maxima, number of gauges per pair, and the sampling pairs (>= 5 gauges,
# regional maximum >= 0.3 m) with the matrix of exact probabilities that k random gauges
# all stay below 0.3 m.
build_sampling <- function(vt, ru) {
  ru <- ru[type == 2 & !is.na(region) & region != ""]
  gauges <- ru[, .(h = max(height_m)), by = .(event_id, region, location)]
  ng <- gauges[, .(n_gauges = .N), by = .(event_id, region)]
  sp <- merge(gauges, vt[!is.na(fc_first), .(event_id, region)], by = c("event_id", "region"))
  sp <- sp[, .(n_g = .N, m_below = sum(h < 0.3), hmax = max(h)), by = .(event_id, region)][n_g >= 5 & hmax >= 0.3]
  K <- max(sp$n_g)
  qmat <- sapply(seq_len(K), function(k) ifelse(sp$n_g >= k, choose(sp$m_below, k) / choose(sp$n_g, k), NA_real_))
  list(ng = ng, sp = sp, qmat = qmat, K = K)
}

q_of <- function(qmat, rows) {
  q <- colMeans(qmat[rows, , drop = FALSE], na.rm = TRUE)
  q[!is.finite(q)] <- 0
  cummin(q)                                   # q(k) cannot increase with k
}

q_at <- function(q, n) ifelse(n <= length(q), q[pmin(n, length(q))], 0)

mle_pi <- function(hit, q) {
  if (!length(hit)) return(NA_real_)
  nll <- function(p) -sum(hit * log(p * (1 - q)) + (1 - hit) * log(1 - p * (1 - q)))
  optimize(nll, c(1e-9, 1 - 1e-9))$minimum
}

estimate <- function(dd, q, shrink = 1) {
  qi <- shrink * q_at(q, dd$n_gauges)
  out <- c(all = mle_pi(dd$hit, qi))
  for (cl in c("0.3-1 m", ">= 1 m")) out[cl] <- mle_pi(dd$hit[dd$fc_class == cl], qi[dd$fc_class == cl])
  out
}
