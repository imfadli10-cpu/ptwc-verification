# functions_scores.R
# Categorical verification scores on count tables (rows = forecast, columns = observed).
# Used by 04_rq1_categorical.R and 07_rq4_sensitivity.R.

gerrity <- function(n) {
  K <- nrow(n); N <- sum(n); if (N == 0) return(NA_real_)
  p <- colSums(n) / N
  cp <- cumsum(p)[-K]
  if (any(cp <= 0 | cp >= 1)) return(NA_real_)     # undefined if an observed class is empty
  a <- (1 - cp) / cp
  s <- matrix(0, K, K)
  for (i in 1:K) for (j in i:K) {
    lo <- if (i > 1) sum(1 / a[seq_len(i - 1)]) else 0
    hi <- if (j < K) sum(a[j:(K - 1)]) else 0
    s[i, j] <- (lo - (j - i) + hi) / (K - 1)
    s[j, i] <- s[i, j]
  }
  sum(n / N * s)
}
multi_scores <- function(n) {
  N <- sum(n); K <- nrow(n)
  pc <- sum(diag(n)) / N
  e <- sum(rowSums(n) * colSums(n)) / N^2
  idx <- row(n) - col(n)
  c(pc = pc, hss = (pc - e) / (1 - e), gss = gerrity(n),
    over = sum(n[idx > 0]) / N, under = sum(n[idx < 0]) / N,
    mean_cat_error = sum(n * idx) / N)
}
binary_scores <- function(a, b, c, d) {                  # a hits, b false alarms, c misses, d correct negatives
  N <- a + b + c + d
  pod <- a / (a + c); far <- b / (a + b); pofd <- b / (b + d)
  e <- ((a + b) * (a + c) + (c + d) * (b + d)) / N
  c(pod = pod, far = far, csi = a / (a + b + c), bias = (a + b) / (a + c),
    pss = pod - pofd, hss = (a + d - e) / (N - e))
}
all_scores <- function(n4) {                            # n4: 4 x 4 counts, categories 0-3
  n3 <- n4[1:3, 1:3]; n3[3, ] <- n3[3, ] + n4[4, 1:3]; n3[, 3] <- n3[, 3] + n4[1:3, 4]; n3[3, 3] <- n3[3, 3] + n4[4, 4]
  t03 <- c(a = sum(n4[2:4, 2:4]), b = sum(n4[2:4, 1]), c = sum(n4[1, 2:4]), d = n4[1, 1])
  t10 <- c(a = sum(n4[3:4, 3:4]), b = sum(n4[3:4, 1:2]), c = sum(n4[1:2, 3:4]), d = sum(n4[1:2, 1:2]))
  m <- multi_scores(n3)
  b03 <- binary_scores(t03["a"], t03["b"], t03["c"], t03["d"])
  b10 <- binary_scores(t10["a"], t10["b"], t10["c"], t10["d"])
  c(setNames(m, paste0("multi_", names(m))),
    setNames(b03, paste0("thr03_", c("pod", "far", "csi", "bias", "pss", "hss"))),
    setNames(b10, paste0("thr10_", c("pod", "far", "csi", "bias", "pss", "hss"))))
}
