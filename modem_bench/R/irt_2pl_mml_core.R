# Unidimensional 2PL marginal maximum likelihood prototype with person-level
# target-aware optimal subsampling. Base R only; standard-normal ability is fixed
# for identification.

normal_gauss_quadrature <- function(nodes = 15L) {
  if (nodes < 3L) stop("At least three quadrature nodes are required.", call. = FALSE)
  jacobi <- matrix(0, nodes, nodes)
  off_diagonal <- sqrt(seq_len(nodes - 1L))
  jacobi[cbind(seq_len(nodes - 1L), 2:nodes)] <- off_diagonal
  jacobi[cbind(2:nodes, seq_len(nodes - 1L))] <- off_diagonal
  eig <- eigen(jacobi, symmetric = TRUE)
  ordering <- order(eig$values)
  list(
    node = eig$values[ordering],
    weight = eig$vectors[1L, ordering]^2
  )
}

log_expit <- function(x) {
  ifelse(x >= 0, -log1p(exp(-x)), x - log1p(exp(x)))
}

log_one_minus_expit <- function(x) {
  ifelse(x >= 0, -x - log1p(exp(-x)), -log1p(exp(x)))
}

evaluate_2pl_mml <- function(parameter, Y, quadrature,
                             case_weights = NULL,
                             keep_individual_scores = FALSE,
                             keep_posterior = FALSE,
                             likelihood_normalizer = NULL) {
  Y <- as.matrix(Y)
  n <- nrow(Y)
  items <- ncol(Y)
  if (length(parameter) != 2L * items) stop("parameter has the wrong length.", call. = FALSE)
  if (!all(Y[!is.na(Y)] %in% c(0, 1))) stop("Observed responses must be binary.", call. = FALSE)
  if (is.null(case_weights)) case_weights <- rep(1, n)
  if (length(case_weights) != n || any(!is.finite(case_weights)) || any(case_weights <= 0)) {
    stop("case_weights must be positive and finite.", call. = FALSE)
  }
  if (is.null(likelihood_normalizer)) {
    likelihood_normalizer <- sum(case_weights)
  }
  if (length(likelihood_normalizer) != 1L ||
      !is.finite(likelihood_normalizer) || likelihood_normalizer <= 0) {
    stop("likelihood_normalizer must be positive and finite.", call. = FALSE)
  }
  # Rescale the numerator weights and the fixed denominator together. This
  # leaves the objective unchanged and preserves an externally supplied HT
  # normalizer such as r * W_N.
  weight_scale <- mean(case_weights)
  case_weights <- case_weights / weight_scale
  likelihood_normalizer <- likelihood_normalizer / weight_scale

  intercept <- parameter[seq_len(items)]
  log_discrimination <- parameter[items + seq_len(items)]
  discrimination <- exp(log_discrimination)
  observed <- !is.na(Y)
  response <- Y
  response[!observed] <- 0
  response <- matrix(as.numeric(response), nrow = n)
  observed_numeric <- matrix(as.numeric(observed), nrow = n)

  q <- length(quadrature$node)
  linear_predictor <- outer(quadrature$node, discrimination) +
    matrix(intercept, q, items, byrow = TRUE)
  probability <- plogis(linear_predictor)
  conditional_loglik <- matrix(0, n, q)

  for (k in seq_len(q)) {
    log_p <- log_expit(linear_predictor[k, ])
    log_one_minus_p <- log_one_minus_expit(linear_predictor[k, ])
    conditional_loglik[, k] <- rowSums(
      response * matrix(log_p, n, items, byrow = TRUE) +
        (observed_numeric - response) *
        matrix(log_one_minus_p, n, items, byrow = TRUE)
    )
  }

  log_joint <- sweep(conditional_loglik, 2L, log(quadrature$weight), "+")
  row_shift <- apply(log_joint, 1L, max)
  joint_scaled <- exp(log_joint - row_shift)
  row_sum <- rowSums(joint_scaled)
  posterior <- joint_scaled / row_sum
  marginal_loglik <- row_shift + log(row_sum)

  score_intercept <- matrix(0, n, items)
  score_log_discrimination <- matrix(0, n, items)
  for (k in seq_len(q)) {
    residual <- (response - matrix(probability[k, ], n, items, byrow = TRUE)) *
      observed_numeric
    posterior_weight <- posterior[, k]
    score_intercept <- score_intercept + residual * posterior_weight
    score_log_discrimination <- score_log_discrimination +
      residual * posterior_weight *
      matrix(discrimination * quadrature$node[k], n, items, byrow = TRUE)
  }
  individual_scores <- cbind(score_intercept, score_log_discrimination)
  gradient_loglik <- colSums(individual_scores * case_weights) /
    likelihood_normalizer
  objective <- -sum(case_weights * marginal_loglik) / likelihood_normalizer

  out <- list(
    objective = objective,
    gradient = -gradient_loglik,
    marginal_loglik = marginal_loglik
  )
  if (keep_individual_scores) out$individual_scores <- individual_scores
  if (keep_posterior) out$posterior <- posterior
  out
}

make_2pl_mml_evaluator <- function(Y, quadrature, case_weights = NULL,
                                   likelihood_normalizer = NULL) {
  cache <- new.env(parent = emptyenv())
  cache$parameter <- NULL
  cache$result <- NULL
  evaluate <- function(parameter) {
    if (is.null(cache$parameter) || length(parameter) != length(cache$parameter) ||
        any(parameter != cache$parameter)) {
      cache$parameter <- parameter
      cache$result <- evaluate_2pl_mml(
        parameter, Y, quadrature, case_weights,
        likelihood_normalizer = likelihood_normalizer
      )
    }
    cache$result
  }
  list(
    fn = function(parameter) evaluate(parameter)$objective,
    gr = function(parameter) evaluate(parameter)$gradient
  )
}

fit_2pl_mml <- function(Y, case_weights = NULL, start = NULL,
                        quadrature = normal_gauss_quadrature(15L),
                        maxit = 250L, reltol = 1e-8,
                        discrimination_bounds = c(0.2, 3.0),
                        intercept_bounds = c(-6, 6),
                        likelihood_normalizer = NULL,
                        pgtol = 0, factr = NULL) {
  Y <- as.matrix(Y)
  items <- ncol(Y)
  if (is.null(start)) {
    if (is.null(case_weights)) {
      proportion <- colMeans(Y, na.rm = TRUE)
    } else {
      if (length(case_weights) != nrow(Y) ||
          any(!is.finite(case_weights)) || any(case_weights <= 0)) {
        stop("case_weights must be positive and finite.", call. = FALSE)
      }
      proportion <- vapply(seq_len(items), function(j) {
        observed <- !is.na(Y[, j])
        sum(case_weights[observed] * Y[observed, j]) /
          sum(case_weights[observed])
      }, numeric(1L))
    }
    proportion <- pmin(pmax(proportion, 0.02), 0.98)
    start <- c(qlogis(proportion), rep(0, items))
  }
  evaluator <- make_2pl_mml_evaluator(
    Y, quadrature, case_weights, likelihood_normalizer
  )
  lower <- c(rep(intercept_bounds[1], items),
             rep(log(discrimination_bounds[1]), items))
  upper <- c(rep(intercept_bounds[2], items),
             rep(log(discrimination_bounds[2]), items))
  # Defaults (pgtol = 0, factr = NULL) reproduce the previous control list:
  # pgtol = 0 is the optim() default and factr = reltol / .Machine$double.eps.
  if (is.null(factr)) factr <- reltol / .Machine$double.eps
  fit <- optim(
    start, evaluator$fn, evaluator$gr,
    method = "L-BFGS-B", lower = lower, upper = upper,
    control = list(maxit = maxit, factr = factr, pgtol = pgtol)
  )
  # Post-hoc stationarity diagnostics with the analytic gradient at the
  # returned solution; they do not affect the estimate.
  solution_gradient <- evaluator$gr(fit$par)
  projected_gradient_inf <- max(abs(
    fit$par - pmin(pmax(fit$par - solution_gradient, lower), upper)
  ))
  interior <- fit$par > lower & fit$par < upper
  gradient_inf <- if (any(interior)) {
    max(abs(solution_gradient[interior]))
  } else 0
  intercept <- fit$par[seq_len(items)]
  log_discrimination <- fit$par[items + seq_len(items)]
  discrimination <- exp(log_discrimination)
  difficulty <- -intercept / discrimination
  list(
    parameter = fit$par,
    intercept = intercept,
    log_discrimination = log_discrimination,
    discrimination = discrimination,
    difficulty = difficulty,
    objective = fit$value,
    converged = fit$convergence == 0,
    convergence_code = fit$convergence,
    message = fit$message,
    counts = fit$counts,
    projected_gradient_inf = projected_gradient_inf,
    gradient_inf = gradient_inf,
    quadrature = quadrature,
    likelihood_normalizer = if (is.null(likelihood_normalizer)) {
      if (is.null(case_weights)) nrow(Y) else sum(case_weights)
    } else likelihood_normalizer
  )
}

compress_2pl_response_patterns <- function(Y, case_weights = NULL) {
  Y <- as.matrix(Y)
  n <- nrow(Y)
  if (is.null(case_weights)) case_weights <- rep(1, n)
  if (length(case_weights) != n || any(!is.finite(case_weights)) || any(case_weights <= 0)) {
    stop("case_weights must be positive and finite.", call. = FALSE)
  }
  encoded <- Y
  encoded[is.na(encoded)] <- -1
  key <- apply(encoded, 1L, paste, collapse = ",")
  first <- !duplicated(key)
  unique_key <- key[first]
  group <- match(key, unique_key)
  pattern_weight <- as.numeric(rowsum(case_weights, group, reorder = FALSE))
  patterns <- Y[first, , drop = FALSE]
  list(
    Y = patterns,
    case_weights = pattern_weight,
    original_n = n,
    pattern_n = nrow(patterns),
    compression_ratio = nrow(patterns) / n
  )
}

fit_2pl_mml_patterns <- function(Y, case_weights = NULL, ...) {
  compressed <- compress_2pl_response_patterns(Y, case_weights)
  fit <- fit_2pl_mml(
    compressed$Y,
    case_weights = compressed$case_weights,
    ...
  )
  c(fit, list(
    original_n = compressed$original_n,
    pattern_n = compressed$pattern_n,
    compression_ratio = compressed$compression_ratio
  ))
}

target_jacobian_2pl <- function(parameter,
                                target = c("difficulty", "joint", "native")) {
  target <- match.arg(target)
  items <- length(parameter) / 2L
  if (target == "native") return(diag(2L * items))
  intercept <- parameter[seq_len(items)]
  log_discrimination <- parameter[items + seq_len(items)]
  discrimination <- exp(log_discrimination)
  difficulty <- -intercept / discrimination
  difficulty_jacobian <- matrix(0, items, 2L * items)
  difficulty_jacobian[cbind(seq_len(items), seq_len(items))] <-
    -1 / discrimination
  difficulty_jacobian[cbind(seq_len(items), items + seq_len(items))] <-
    -difficulty
  if (target == "difficulty") return(difficulty_jacobian)
  rbind(
    difficulty_jacobian,
    cbind(matrix(0, items, items), diag(items))
  )
}

lower_bounded_optimal_probabilities <- function(raw, total_mass = 1,
                                                lower_bound = 0) {
  raw <- as.numeric(raw)
  count <- length(raw)
  if (!count || any(!is.finite(raw)) || any(raw < 0)) {
    stop("raw sampling scores must be finite and nonnegative.", call. = FALSE)
  }
  if (length(total_mass) != 1L || !is.finite(total_mass) || total_mass <= 0) {
    stop("total_mass must be positive and finite.", call. = FALSE)
  }
  if (length(lower_bound) != 1L || !is.finite(lower_bound) ||
      lower_bound < 0 || count * lower_bound > total_mass + 1e-12) {
    stop("The probability lower bound is infeasible.", call. = FALSE)
  }
  residual_mass <- total_mass - count * lower_bound
  if (residual_mass <= 1e-14) return(rep(total_mass / count, count))
  if (sum(raw) <= 0) return(rep(total_mass / count, count))

  mass_difference <- function(multiplier) {
    sum(pmax(lower_bound, multiplier * raw)) - total_mass
  }
  upper <- total_mass / sum(raw)
  while (mass_difference(upper) < 0) upper <- 2 * upper
  multiplier <- uniroot(mass_difference, c(0, upper), tol = 1e-12)$root
  probability <- pmax(lower_bound, multiplier * raw)
  # Remove only floating-point mass error; this does not change the KKT set.
  probability[which.max(probability)] <- probability[which.max(probability)] +
    total_mass - sum(probability)
  if (any(probability < lower_bound - 1e-10) ||
      abs(sum(probability) - total_mass) > 1e-10) {
    stop("Failed to construct lower-bounded optimal probabilities.",
         call. = FALSE)
  }
  probability
}

constrained_sampling_probabilities_2pl <- function(raw, strata = NULL,
                                                   base_weights = NULL,
                                                   lower_bound = 0) {
  n <- length(raw)
  if (is.null(base_weights)) base_weights <- rep(1, n)
  if (length(base_weights) != n || any(!is.finite(base_weights)) ||
      any(base_weights <= 0)) {
    stop("base_weights must be positive and finite.", call. = FALSE)
  }
  if (is.null(strata)) {
    return(lower_bounded_optimal_probabilities(raw, 1, lower_bound))
  }
  if (length(strata) != n || any(is.na(strata))) {
    stop("strata must be complete and have one value per person.", call. = FALSE)
  }
  strata <- as.factor(strata)
  probability <- numeric(n)
  for (level in levels(strata)) {
    index <- which(strata == level)
    stratum_mass <- sum(base_weights[index]) / sum(base_weights)
    probability[index] <- lower_bounded_optimal_probabilities(
      raw[index], total_mass = stratum_mass, lower_bound = lower_bound
    )
  }
  probability
}

sampling_probabilities_2pl <- function(Y, pilot_fit,
                                       method = c("target_optimal", "uniform"),
                                       target = c("difficulty", "joint", "native"),
                                       floor_mixture = 0.02,
                                       strata = NULL,
                                       base_weights = NULL,
                                       regularization = c("mixture", "lower_bound"),
                                       curvature = c("opg", "hessian")) {
  method <- match.arg(method)
  target <- match.arg(target)
  regularization <- match.arg(regularization)
  curvature <- match.arg(curvature)
  n <- nrow(Y)
  if (is.null(base_weights)) base_weights <- rep(1, n)
  if (length(base_weights) != n || any(!is.finite(base_weights)) ||
      any(base_weights <= 0)) {
    stop("base_weights must be positive and finite.", call. = FALSE)
  }
  if (method == "uniform") return(rep(1 / n, n))
  if (floor_mixture < 0 || floor_mixture >= 1) {
    stop("floor_mixture must be in [0,1).", call. = FALSE)
  }

  pilot_eval <- evaluate_2pl_mml(
    pilot_fit$parameter, Y, pilot_fit$quadrature,
    keep_individual_scores = TRUE
  )
  if (curvature == "opg") {
    # The full score pass is required to form the sampling probabilities anyway.
    # Its outer-product matrix is a Fisher-information proxy under correct MML
    # specification. It is not silently identified with the observed Hessian.
    weighted_scores <- sweep(
      pilot_eval$individual_scores, 1L, sqrt(base_weights), "*"
    )
    information <- crossprod(weighted_scores) / sum(base_weights)
  } else {
    evaluator <- make_2pl_mml_evaluator(
      Y, pilot_fit$quadrature, case_weights = base_weights
    )
    information <- optimHess(
      pilot_fit$parameter, evaluator$fn, evaluator$gr
    )
    information <- (information + t(information)) / 2
  }
  inverse_information <- tryCatch(solve(information), error = function(e) NULL)
  if (is.null(inverse_information)) {
    stop("Pilot marginal information is singular.", call. = FALSE)
  }
  G <- target_jacobian_2pl(pilot_fit$parameter, target)
  estimating_contribution <- sweep(
    pilot_eval$individual_scores, 1L, base_weights, "*"
  )
  target_influence <- estimating_contribution %*%
    inverse_information %*% t(G)
  raw <- sqrt(rowSums(target_influence^2))
  if (!is.finite(sum(raw)) || sum(raw) <= 0) {
    stop("Degenerate 2PL sampling scores.", call. = FALSE)
  }
  if (regularization == "lower_bound") {
    return(constrained_sampling_probabilities_2pl(
      raw, strata = strata, base_weights = base_weights,
      lower_bound = floor_mixture / n
    ))
  }
  if (is.null(strata)) {
    base <- raw / sum(raw)
  } else {
    if (length(strata) != n || any(is.na(strata))) {
      stop("strata must be complete and have one value per person.", call. = FALSE)
    }
    strata <- as.factor(strata)
    base <- numeric(n)
    for (level in levels(strata)) {
      index <- which(strata == level)
      stratum_mass <- sum(base_weights[index]) / sum(base_weights)
      within_raw <- raw[index]
      if (!is.finite(sum(within_raw)) || sum(within_raw) <= 0) {
        base[index] <- stratum_mass / length(index)
      } else {
        base[index] <- stratum_mass * within_raw / sum(within_raw)
      }
    }
  }
  (1 - floor_mixture) * base + floor_mixture / n
}

fit_2pl_mml_two_stage <- function(Y, r0, r,
                                  method = c("target_optimal", "uniform"),
                                  target = c("difficulty", "joint", "native"),
                                  floor_mixture = 0.02,
                                  quadrature = normal_gauss_quadrature(15L),
                                  compute_variance = TRUE,
                                  strata = NULL,
                                  discrimination_bounds = c(0.2, 3.0),
                                  intercept_bounds = c(-6, 6),
                                  base_weights = NULL,
                                  regularization = c("mixture", "lower_bound"),
                                  curvature = c("opg", "hessian")) {
  method <- match.arg(method)
  target <- match.arg(target)
  regularization <- match.arg(regularization)
  curvature <- match.arg(curvature)
  Y <- as.matrix(Y)
  n <- nrow(Y)
  if (is.null(base_weights)) base_weights <- rep(1, n)
  if (length(base_weights) != n || any(!is.finite(base_weights)) ||
      any(base_weights <= 0)) {
    stop("base_weights must be positive and finite.", call. = FALSE)
  }
  if (method == "uniform") {
    pilot_fit <- NULL
    probability <- rep(1 / n, n)
    final_start <- NULL
  } else {
    pilot_index <- sample.int(n, r0, replace = TRUE)
    pilot_Y <- Y[pilot_index, , drop = FALSE]
    pilot_fit <- fit_2pl_mml(
      pilot_Y, case_weights = base_weights[pilot_index],
      quadrature = quadrature,
      discrimination_bounds = discrimination_bounds,
      intercept_bounds = intercept_bounds
    )
    if (!pilot_fit$converged) {
      return(list(converged = FALSE, stage = "pilot", message = pilot_fit$message))
    }
    probability <- sampling_probabilities_2pl(
      Y, pilot_fit, method, target, floor_mixture, strata, base_weights,
      regularization = regularization, curvature = curvature
    )
    final_start <- pilot_fit$parameter
  }
  main_index <- sample.int(n, r, replace = TRUE, prob = probability)
  estimation_Y <- Y[main_index, , drop = FALSE]
  sampled_probability <- probability[main_index]
  sampled_base_weights <- base_weights[main_index]
  final_fit <- fit_2pl_mml(
    estimation_Y,
    case_weights = sampled_base_weights / sampled_probability,
    start = final_start,
    quadrature = quadrature,
    discrimination_bounds = discrimination_bounds,
    intercept_bounds = intercept_bounds,
    likelihood_normalizer = r * sum(base_weights)
  )
  variance <- if (final_fit$converged && compute_variance) {
    estimate_2pl_two_stage_covariance(
      estimation_Y, final_fit, sampled_probability,
      full_n = n, target = target,
      sampled_base_weights = sampled_base_weights,
      full_weight_sum = sum(base_weights)
    )
  } else {
    list(covariance_target = NULL, standard_error_target = NULL)
  }
  c(final_fit, list(
    stage = "final",
    pilot_used_for_estimation = FALSE,
    min_probability = min(probability),
    max_probability = max(probability),
    effective_probability_n = 1 / sum(probability^2),
    full_weight_sum = sum(base_weights),
    probability_regularization = regularization,
    probability_curvature = curvature,
    covariance_target = variance$covariance_target,
    standard_error_target = variance$standard_error_target,
    ht_normalizer_ratio = if (is.null(variance$ht_normalizer_ratio)) {
      NA_real_
    } else variance$ht_normalizer_ratio
  ))
}

estimate_2pl_two_stage_covariance <- function(sampled_Y, final_fit,
                                              sampled_probability, full_n,
                                              target = c("difficulty", "joint", "native"),
                                              sampled_base_weights = NULL,
                                              full_weight_sum = NULL) {
  target <- match.arg(target)
  sampled_Y <- as.matrix(sampled_Y)
  m <- nrow(sampled_Y)
  if (length(sampled_probability) != m ||
      any(!is.finite(sampled_probability)) ||
      any(sampled_probability <= 0)) {
    stop("Invalid sampled probabilities for 2PL covariance.", call. = FALSE)
  }
  if (is.null(sampled_base_weights)) sampled_base_weights <- rep(1, m)
  if (length(sampled_base_weights) != m ||
      any(!is.finite(sampled_base_weights)) ||
      any(sampled_base_weights <= 0)) {
    stop("Invalid sampled base weights for 2PL covariance.", call. = FALSE)
  }
  if (is.null(full_weight_sum)) full_weight_sum <- full_n
  if (length(full_weight_sum) != 1L || !is.finite(full_weight_sum) ||
      full_weight_sum <= 0) {
    stop("full_weight_sum must be positive and finite.", call. = FALSE)
  }
  case_weights <- sampled_base_weights / sampled_probability
  evaluator <- make_2pl_mml_evaluator(
    sampled_Y, final_fit$quadrature, case_weights,
    likelihood_normalizer = m * full_weight_sum
  )
  bread <- optimHess(final_fit$parameter, evaluator$fn, evaluator$gr)
  bread <- (bread + t(bread)) / 2
  inverse_bread <- tryCatch(solve(bread), error = function(e) NULL)
  if (is.null(inverse_bread) || any(!is.finite(inverse_bread))) {
    stop("Singular weighted 2PL information in covariance estimator.",
         call. = FALSE)
  }
  score <- evaluate_2pl_mml(
    final_fit$parameter, sampled_Y, final_fit$quadrature,
    keep_individual_scores = TRUE
  )$individual_scores
  weighted_score <- sweep(score, 1L, sampled_base_weights, "*")
  weighted_score <- sweep(weighted_score, 1L, sampled_probability, "/")
  centered_score <- sweep(weighted_score, 2L, colMeans(weighted_score), "-")
  meat <- crossprod(centered_score) /
    (m * (m - 1L) * full_weight_sum^2)
  covariance_parameter <- inverse_bread %*% meat %*% inverse_bread
  G <- target_jacobian_2pl(final_fit$parameter, target)
  covariance_target <- G %*% covariance_parameter %*% t(G)
  covariance_target <- (covariance_target + t(covariance_target)) / 2
  list(
    covariance_parameter = covariance_parameter,
    covariance_target = covariance_target,
    standard_error_target = sqrt(pmax(diag(covariance_target), 0)),
    bread = bread,
    meat = meat,
    ht_normalizer_ratio = sum(case_weights) / (m * full_weight_sum)
  )
}

simulate_2pl <- function(n, difficulty, discrimination,
                         missing_probability = 0) {
  items <- length(difficulty)
  if (length(discrimination) != items) stop("Parameter lengths differ.", call. = FALSE)
  theta <- rnorm(n)
  probability <- plogis(
    outer(theta, discrimination) -
      matrix(discrimination * difficulty, n, items, byrow = TRUE)
  )
  Y <- matrix(rbinom(n * items, 1, probability), n, items)
  if (missing_probability > 0) {
    missing <- matrix(runif(n * items) < missing_probability, n, items)
    Y[missing] <- NA
  }
  Y
}
