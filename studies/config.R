# Shared configuration for Studies A-C. Source after R/mirt_subsampling_core.R.

study_items <- function(D, per_dim = 12L, guessing_share = 2 / 3) {
  J <- D * per_dim
  n_free <- round(guessing_share * per_dim)
  free <- rep(c(rep(TRUE, n_free), rep(FALSE, per_dim - n_free)), D)
  data.frame(
    dim = rep(seq_len(D), each = per_dim),
    difficulty = rep(seq(-2, 2, length.out = per_dim), D),
    discrimination = rep(seq(0.8, 1.8, length.out = per_dim), D),
    guessing = ifelse(free, rep(seq(0.10, 0.25, length.out = per_dim), D), 0),
    free = free
  )
}

study_correlation <- function(D) {
  if (D == 1L) return(matrix(1, 1, 1))
  if (D == 2L) return(matrix(c(1, 0.5, 0.5, 1), 2, 2))
  matrix(c(1, 0.3, 0.5,
           0.3, 1, 0.6,
           0.5, 0.6, 1), 3, 3)
}

# Connected three-booklet design: each booklet omits one third of each
# dimension's items, so every pair of booklets shares items on every dimension.
study_booklets <- function(D, per_dim = 12L) {
  third <- split(seq_len(per_dim), rep(1:3, each = per_dim / 3))
  lapply(1:3, function(b) {
    keep <- unlist(third[-b])
    unlist(lapply(seq_len(D), function(k) (k - 1L) * per_dim + keep))
  })
}

study_nodes <- function(D) c(`1` = 11L, `2` = 11L, `3` = 11L)[[as.character(D)]]

study_penalty <- function(strength = 0.005) mirt_penalty(guessing_strength = strength)

# Seeds: disjoint streams per study, cell and replicate (all below 2^31).
study_seed <- function(study, cell, rep, stream = c("data", "pilot", "final", "stage2")) {
  stream <- match.arg(stream)
  base <- c(A = 1.1e8, B = 1.3e8, C = 1.5e8)[[study]]
  off <- c(data = 0, pilot = 1e7, final = 2e7, stage2 = 3e7)[[stream]]
  as.integer(base + off + 1e4 * cell + rep)
}

# Tight optimizer settings for all reruns (projected-gradient check reported).
fit_controls <- list(factr = 1e5, pgtol = 1e-8, maxit = 2000L)

dataset_mcse <- function(x) sd(x) / sqrt(length(x))

paired_summary <- function(a, b) {
  d <- a - b
  tt <- qt(0.975, length(d) - 1L)
  c(mean_a = mean(a), mean_b = mean(b), diff = mean(d),
    lo = mean(d) - tt * dataset_mcse(d), hi = mean(d) + tt * dataset_mcse(d),
    reduction_pct = 100 * mean(d) / mean(a))
}
