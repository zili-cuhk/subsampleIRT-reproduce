# Exact binary Rasch CML and person-level subsampling prototype.
#
# The implementation enumerates all 2^J response patterns. It is intentionally
# simple and independently checkable for small-J validation. It must be replaced
# by an elementary-symmetric-function recursion before large-J formal runs.

expit <- function(x) {
  1 / (1 + exp(-x))
}

rasch_patterns <- function(items) {
  if (items < 2L) stop("At least two items are required.", call. = FALSE)
  if (items > 20L) {
    stop("Enumeration prototype is restricted to at most 20 items.", call. = FALSE)
  }
  out <- as.matrix(expand.grid(rep(list(0:1), items)))
  storage.mode(out) <- "double"
  colnames(out) <- paste0("item", seq_len(items))
  out
}

rasch_constraint_matrix <- function(items) {
  # Q is an orthonormal basis for 1^perp. Thus delta = Q %*% eta enforces
  # sum(delta)=0 and ||eta||=||delta||. The latter makes an A-optimal criterion
  # for all item difficulties invariant to the chosen reduced coordinates.
  raw_basis <- rbind(diag(items - 1L), rep(-1, items - 1L))
  qr.Q(qr(raw_basis), complete = FALSE)
}

rasch_conditional_cache_enumeration <- function(delta, patterns) {
  items <- length(delta)
  scores <- rowSums(patterns)
  mu <- matrix(0, items + 1L, items)
  covariance <- vector("list", items + 1L)
  log_normalizer <- numeric(items + 1L)

  for (s in 0:items) {
    pat <- patterns[scores == s, , drop = FALSE]
    log_weight <- drop(-pat %*% delta)
    shift <- max(log_weight)
    weight <- exp(log_weight - shift)
    probability <- weight / sum(weight)
    mean_pattern <- colSums(pat * probability)
    centered <- sweep(pat, 2L, mean_pattern, "-")

    mu[s + 1L, ] <- mean_pattern
    covariance[[s + 1L]] <- crossprod(centered, centered * probability)
    log_normalizer[s + 1L] <- shift + log(sum(weight))
  }

  list(mu = mu, covariance = covariance, log_normalizer = log_normalizer)
}

polynomial_divide_linear <- function(coefficient, weight) {
  # If E(t)=(1+weight*t)Q(t), coefficient and Q may share any common
  # positive scaling constant. This recurrence therefore also works with a
  # globally scaled elementary-symmetric polynomial.
  degree <- length(coefficient) - 1L
  quotient <- numeric(degree)
  quotient[1L] <- coefficient[1L]
  if (degree >= 2L) {
    for (s in 1:(degree - 1L)) {
      quotient[s + 1L] <- coefficient[s + 1L] - weight * quotient[s]
    }
  }
  quotient
}

rasch_conditional_cache_dp <- function(delta) {
  # Dynamic-programming cache based on elementary symmetric functions.
  # Complexity is O(J^3) for all pairwise conditional moments, versus O(2^J)
  # pattern enumeration. The current implementation targets moderate J and
  # explicitly fails if coefficient arithmetic becomes non-finite.
  delta <- as.numeric(delta - mean(delta))
  items <- length(delta)
  weight <- exp(-delta)
  if (any(!is.finite(weight))) {
    stop("Non-finite Rasch item weights in CML recursion.", call. = FALSE)
  }

  elementary <- numeric(items + 1L)
  elementary[1L] <- 1
  for (j in seq_len(items)) {
    for (s in j:1L) {
      elementary[s + 1L] <- elementary[s + 1L] +
        weight[j] * elementary[s]
    }
  }
  if (any(!is.finite(elementary)) || any(elementary <= 0)) {
    stop(paste0(
      "Elementary-symmetric recursion overflowed or underflowed; ",
      "a log-scaled implementation is required for this parameter range."
    ), call. = FALSE)
  }

  single_exclusion <- matrix(0, items, items)
  for (j in seq_len(items)) {
    single_exclusion[j, ] <- polynomial_divide_linear(elementary, weight[j])
  }

  mu <- matrix(0, items + 1L, items)
  covariance <- lapply(0:items, function(s) matrix(0, items, items))
  mu[items + 1L, ] <- 1

  if (items >= 2L) {
    for (s in 1:(items - 1L)) {
      mu[s + 1L, ] <- weight * single_exclusion[, s] / elementary[s + 1L]
    }

    second_moment <- lapply(0:items, function(s) matrix(0, items, items))
    for (s in 1:items) diag(second_moment[[s + 1L]]) <- mu[s + 1L, ]

    if (items >= 3L) {
      for (j in seq_len(items - 1L)) {
        for (k in (j + 1L):items) {
          double_exclusion <- polynomial_divide_linear(
            single_exclusion[j, ], weight[k]
          )
          for (s in 2:(items - 1L)) {
            joint <- weight[j] * weight[k] * double_exclusion[s - 1L] /
              elementary[s + 1L]
            second_moment[[s + 1L]][j, k] <- joint
            second_moment[[s + 1L]][k, j] <- joint
          }
        }
      }
    }

    for (s in 1:(items - 1L)) {
      covariance[[s + 1L]] <- second_moment[[s + 1L]] -
        tcrossprod(mu[s + 1L, ])
      covariance[[s + 1L]] <-
        (covariance[[s + 1L]] + t(covariance[[s + 1L]])) / 2
    }
  }

  list(
    mu = mu,
    covariance = covariance,
    log_normalizer = log(elementary),
    elementary = elementary
  )
}

rasch_conditional_cache <- function(delta, patterns = NULL) {
  if (is.null(patterns)) {
    rasch_conditional_cache_dp(delta)
  } else {
    rasch_conditional_cache_enumeration(delta, patterns)
  }
}

rasch_cml_components <- function(Y, delta, patterns = NULL, case_weights = NULL,
                                 keep_individual_scores = FALSE) {
  Y <- as.matrix(Y)
  n <- nrow(Y)
  items <- ncol(Y)
  if (length(delta) != items) stop("delta has the wrong length.", call. = FALSE)
  if (!all(Y %in% c(0, 1))) stop("Y must be a binary response matrix.", call. = FALSE)
  if (is.null(case_weights)) case_weights <- rep(1, n)
  if (length(case_weights) != n || any(!is.finite(case_weights)) || any(case_weights <= 0)) {
    stop("case_weights must be positive and finite.", call. = FALSE)
  }

  # Rescaling all case weights by a common constant leaves the estimator intact
  # and prevents very large inverse-probability weights from degrading numerics.
  case_weights <- case_weights / mean(case_weights)
  cache <- rasch_conditional_cache(delta, patterns)
  total_score <- rowSums(Y)
  expected <- cache$mu[total_score + 1L, , drop = FALSE]
  individual_scores <- expected - Y
  score <- colSums(individual_scores * case_weights)
  information <- matrix(0, items, items)

  for (s in 0:items) {
    group_weight <- sum(case_weights[total_score == s])
    if (group_weight > 0) {
      information <- information + group_weight * cache$covariance[[s + 1L]]
    }
  }

  loglik <- sum(case_weights *
                  (-drop(Y %*% delta) - cache$log_normalizer[total_score + 1L]))
  out <- list(loglik = loglik, score = score, information = information)
  if (keep_individual_scores) out$individual_scores <- individual_scores
  out
}

rasch_cml_sufficient_statistics <- function(Y, case_weights = NULL) {
  Y <- as.matrix(Y)
  n <- nrow(Y)
  items <- ncol(Y)
  if (!all(Y %in% c(0, 1))) stop("Y must be a binary response matrix.", call. = FALSE)
  if (is.null(case_weights)) case_weights <- rep(1, n)
  if (length(case_weights) != n || any(!is.finite(case_weights)) || any(case_weights <= 0)) {
    stop("case_weights must be positive and finite.", call. = FALSE)
  }
  case_weights <- case_weights / mean(case_weights)
  total_score <- rowSums(Y)
  list(
    items = items,
    item_totals = colSums(Y * case_weights),
    score_frequencies = vapply(
      0:items, function(s) sum(case_weights[total_score == s]), numeric(1)
    ),
    total_weight = sum(case_weights)
  )
}

rasch_cml_components_aggregated <- function(statistics, delta,
                                            patterns = NULL) {
  items <- statistics$items
  if (length(delta) != items) stop("delta has the wrong length.", call. = FALSE)
  cache <- rasch_conditional_cache(delta, patterns)
  score <- colSums(cache$mu * statistics$score_frequencies) -
    statistics$item_totals
  information <- matrix(0, items, items)
  for (s in 0:items) {
    information <- information + statistics$score_frequencies[s + 1L] *
      cache$covariance[[s + 1L]]
  }
  loglik <- -sum(statistics$item_totals * delta) -
    sum(statistics$score_frequencies * cache$log_normalizer)
  list(loglik = loglik, score = score, information = information)
}

fit_rasch_cml_aggregated <- function(Y = NULL, statistics = NULL,
                                     case_weights = NULL, start = NULL,
                                     maxit = 60L, tol = 1e-9,
                                     patterns = NULL) {
  if (is.null(statistics)) {
    if (is.null(Y)) stop("Supply Y or sufficient statistics.", call. = FALSE)
    statistics <- rasch_cml_sufficient_statistics(Y, case_weights)
  }
  items <- statistics$items
  Q <- rasch_constraint_matrix(items)
  eta <- if (is.null(start)) rep(0, items - 1L) else {
    start <- as.numeric(start)
    if (length(start) != items) stop("start has the wrong length.", call. = FALSE)
    drop(crossprod(Q, start - mean(start)))
  }

  converged <- FALSE
  reason <- "maximum iterations reached"
  iterations <- 0L
  for (iter in seq_len(maxit)) {
    iterations <- iter
    delta <- drop(Q %*% eta)
    comp <- rasch_cml_components_aggregated(statistics, delta, patterns)
    score_eta <- drop(crossprod(Q, comp$score))
    information_eta <- crossprod(Q, comp$information %*% Q)
    if (max(abs(score_eta)) < tol) {
      converged <- TRUE
      reason <- "score tolerance reached"
      break
    }
    step <- tryCatch(solve(information_eta, score_eta),
                     error = function(e) rep(NA_real_, items - 1L))
    if (any(!is.finite(step))) {
      reason <- "singular conditional information"
      break
    }
    accepted <- FALSE
    scale <- 1
    for (halving in 0:25) {
      candidate <- eta + scale * step
      candidate_delta <- drop(Q %*% candidate)
      candidate_loglik <- rasch_cml_components_aggregated(
        statistics, candidate_delta, patterns
      )$loglik
      if (is.finite(candidate_loglik) && candidate_loglik >= comp$loglik - 1e-10) {
        eta <- candidate
        accepted <- TRUE
        break
      }
      scale <- scale / 2
    }
    if (!accepted) {
      reason <- "step halving failed"
      break
    }
    if (max(abs(scale * step)) < tol) {
      converged <- TRUE
      reason <- "step tolerance reached"
      break
    }
  }
  delta <- drop(Q %*% eta)
  final <- rasch_cml_components_aggregated(statistics, delta, patterns)
  list(
    delta = delta,
    loglik = final$loglik,
    converged = converged,
    reason = reason,
    iterations = iterations,
    score_max = max(abs(drop(crossprod(Q, final$score)))),
    constraint_sum = sum(delta),
    statistics = statistics
  )
}

fit_rasch_cml <- function(Y, case_weights = NULL, start = NULL,
                          maxit = 60L, tol = 1e-9, patterns = NULL) {
  Y <- as.matrix(Y)
  items <- ncol(Y)
  C <- rasch_constraint_matrix(items)
  alpha <- if (is.null(start)) rep(0, items - 1L) else {
    start <- as.numeric(start)
    if (length(start) != items) stop("start has the wrong length.", call. = FALSE)
    drop(qr.solve(C, start - mean(start)))
  }

  converged <- FALSE
  reason <- "maximum iterations reached"
  iterations <- 0L

  for (iter in seq_len(maxit)) {
    iterations <- iter
    delta <- drop(C %*% alpha)
    comp <- rasch_cml_components(Y, delta, patterns, case_weights)
    score_alpha <- drop(crossprod(C, comp$score))
    information_alpha <- crossprod(C, comp$information %*% C)

    if (max(abs(score_alpha)) < tol) {
      converged <- TRUE
      reason <- "score tolerance reached"
      break
    }

    step <- tryCatch(solve(information_alpha, score_alpha),
                     error = function(e) rep(NA_real_, items - 1L))
    if (any(!is.finite(step))) {
      reason <- "singular conditional information"
      break
    }

    # Step halving preserves the concavity-based ascent property without adding
    # an undocumented ridge or changing the Rasch objective.
    accepted <- FALSE
    scale <- 1
    for (halving in 0:25) {
      candidate <- alpha + scale * step
      candidate_delta <- drop(C %*% candidate)
      candidate_loglik <- rasch_cml_components(
        Y, candidate_delta, patterns, case_weights
      )$loglik
      if (is.finite(candidate_loglik) && candidate_loglik >= comp$loglik - 1e-10) {
        alpha <- candidate
        accepted <- TRUE
        break
      }
      scale <- scale / 2
    }
    if (!accepted) {
      reason <- "step halving failed"
      break
    }
    if (max(abs(scale * step)) < tol) {
      converged <- TRUE
      reason <- "step tolerance reached"
      break
    }
  }

  delta <- drop(C %*% alpha)
  final <- rasch_cml_components(Y, delta, patterns, case_weights)
  list(
    delta = delta,
    loglik = final$loglik,
    converged = converged,
    reason = reason,
    iterations = iterations,
    score_max = max(abs(drop(crossprod(C, final$score)))),
    constraint_sum = sum(delta)
  )
}

rasch_sampling_probabilities <- function(Y, pilot_delta, method,
                                         floor_mixture = 0.02,
                                         patterns = NULL) {
  method <- match.arg(method, c("mmse", "score_norm", "uniform"))
  Y <- as.matrix(Y)
  n <- nrow(Y)
  items <- ncol(Y)
  if (method == "uniform") return(rep(1 / n, n))
  if (floor_mixture < 0 || floor_mixture >= 1) {
    stop("floor_mixture must be in [0, 1).", call. = FALSE)
  }
  C <- rasch_constraint_matrix(items)
  comp <- rasch_cml_components(
    Y, pilot_delta, patterns, keep_individual_scores = TRUE
  )
  score_reduced <- comp$individual_scores %*% C
  if (method == "mmse") {
    information_reduced <- crossprod(C, (comp$information / n) %*% C)
    inverse_information <- tryCatch(solve(information_reduced),
                                    error = function(e) NULL)
    if (is.null(inverse_information)) {
      stop("Cannot compute mMSE probabilities: singular pilot information.",
           call. = FALSE)
    }
    influence <- score_reduced %*% inverse_information
    raw <- sqrt(rowSums(influence^2))
  } else {
    raw <- sqrt(rowSums(score_reduced^2))
  }

  if (!is.finite(sum(raw)) || sum(raw) <= 0) {
    stop("Degenerate sampling scores.", call. = FALSE)
  }
  base <- raw / sum(raw)
  (1 - floor_mixture) * base + floor_mixture / n
}

fit_rasch_cml_two_stage <- function(Y, r0, r, method,
                                    floor_mixture = 0.02,
                                    patterns = NULL) {
  method <- match.arg(method, c("mmse", "score_norm", "uniform"))
  Y <- as.matrix(Y)
  n <- nrow(Y)
  items <- ncol(Y)
  pilot_index <- sample.int(n, r0, replace = TRUE)
  pilot_fit <- fit_rasch_cml(Y[pilot_index, , drop = FALSE], patterns = patterns)
  if (!pilot_fit$converged) {
    return(list(converged = FALSE, reason = paste("pilot:", pilot_fit$reason)))
  }

  probability <- rasch_sampling_probabilities(
    Y, pilot_fit$delta, method, floor_mixture, patterns
  )
  main_index <- sample.int(n, r, replace = TRUE, prob = probability)
  combined_Y <- rbind(Y[pilot_index, , drop = FALSE],
                      Y[main_index, , drop = FALSE])
  sampled_probability <- c(rep(1 / n, r0), probability[main_index])
  combined_weight <- 1 / sampled_probability
  final_fit <- fit_rasch_cml(
    combined_Y,
    case_weights = combined_weight,
    start = pilot_fit$delta,
    patterns = patterns
  )

  variance <- if (final_fit$converged) {
    estimate_two_stage_cml_covariance(
      combined_Y, final_fit$delta, sampled_probability, patterns
    )
  } else {
    list(covariance_delta = matrix(NA_real_, items, items),
         standard_error_delta = rep(NA_real_, items))
  }

  c(final_fit, list(
    pilot_converged = pilot_fit$converged,
    min_probability = min(probability),
    max_probability = max(probability),
    effective_probability_n = 1 / sum(probability^2),
    covariance_delta = variance$covariance_delta,
    standard_error_delta = variance$standard_error_delta
  ))
}

estimate_two_stage_cml_covariance <- function(sampled_Y, delta,
                                              sampled_probability,
                                              patterns = NULL) {
  sampled_Y <- as.matrix(sampled_Y)
  m <- nrow(sampled_Y)
  items <- ncol(sampled_Y)
  if (length(sampled_probability) != m ||
      any(!is.finite(sampled_probability)) ||
      any(sampled_probability <= 0)) {
    stop("Invalid sampled probabilities for covariance estimation.",
         call. = FALSE)
  }

  # n cancels algebraically from the sandwich, so n=1 can be used in both
  # Ahat and the weighted score second moment. Keeping the 1/pi factors explicit
  # makes clear that pilot and main draws both contribute to the variance.
  Q <- rasch_constraint_matrix(items)
  cache <- rasch_conditional_cache(delta, patterns)
  total_score <- rowSums(sampled_Y)
  expected <- cache$mu[total_score + 1L, , drop = FALSE]
  score_reduced <- (expected - sampled_Y) %*% Q
  weighted_score <- sweep(score_reduced, 1L, sampled_probability, "/")
  Bhat <- crossprod(weighted_score) / m^2

  Ahat <- matrix(0, items - 1L, items - 1L)
  for (k in seq_len(m)) {
    info_reduced <- crossprod(
      Q, cache$covariance[[total_score[k] + 1L]] %*% Q
    )
    Ahat <- Ahat + info_reduced / sampled_probability[k]
  }
  Ahat <- Ahat / m

  inverse_A <- tryCatch(solve(Ahat), error = function(e) NULL)
  if (is.null(inverse_A)) {
    stop("Singular two-stage information in covariance estimator.",
         call. = FALSE)
  }
  covariance_reduced <- inverse_A %*% Bhat %*% inverse_A
  covariance_delta <- Q %*% covariance_reduced %*% t(Q)
  covariance_delta <- (covariance_delta + t(covariance_delta)) / 2

  list(
    covariance_delta = covariance_delta,
    standard_error_delta = sqrt(pmax(diag(covariance_delta), 0)),
    Ahat = Ahat,
    Bhat = Bhat
  )
}

simulate_rasch <- function(n, delta, ability_sd = 1) {
  theta <- rnorm(n, sd = ability_sd)
  probability <- outer(theta, delta, function(th, de) expit(th - de))
  matrix(rbinom(length(probability), 1, probability), nrow = n)
}
