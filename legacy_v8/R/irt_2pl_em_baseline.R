# Transparent standard EM baseline for unidimensional 2PL marginal maximum
# likelihood. This is an independently implemented reference, not a replacement
# for comparison with production IRT software.

m_step_2pl_item <- function(expected_correct, expected_total,
                             quadrature_node, start,
                             discrimination_bounds = c(0.2, 3.0),
                             intercept_bounds = c(-6, 6)) {
  fn <- function(parameter) {
    intercept <- parameter[1]
    discrimination <- exp(parameter[2])
    eta <- intercept + discrimination * quadrature_node
    probability <- plogis(eta)
    -sum(
      expected_correct * log_expit(eta) +
        (expected_total - expected_correct) * log_one_minus_expit(eta)
    ) / sum(expected_total)
  }
  gr <- function(parameter) {
    intercept <- parameter[1]
    discrimination <- exp(parameter[2])
    eta <- intercept + discrimination * quadrature_node
    residual <- expected_correct - expected_total * plogis(eta)
    -c(
      sum(residual),
      sum(residual * discrimination * quadrature_node)
    ) / sum(expected_total)
  }
  optim(
    start, fn, gr, method = "L-BFGS-B",
    lower = c(intercept_bounds[1], log(discrimination_bounds[1])),
    upper = c(intercept_bounds[2], log(discrimination_bounds[2])),
    control = list(maxit = 100L, factr = 1e7)
  )$par
}

fit_2pl_em <- function(Y, case_weights = NULL, start = NULL,
                       quadrature = normal_gauss_quadrature(15L),
                       maxit = 200L, tolerance = 1e-6,
                       discrimination_bounds = c(0.2, 3.0),
                       intercept_bounds = c(-6, 6),
                       keep_history = FALSE) {
  Y <- as.matrix(Y)
  n <- nrow(Y)
  items <- ncol(Y)
  if (is.null(case_weights)) case_weights <- rep(1, n)
  if (length(case_weights) != n || any(!is.finite(case_weights)) || any(case_weights <= 0)) {
    stop("case_weights must be positive and finite.", call. = FALSE)
  }
  case_weights <- case_weights / mean(case_weights)
  if (is.null(start)) {
    proportion <- pmin(pmax(colMeans(Y, na.rm = TRUE), 0.02), 0.98)
    parameter <- c(qlogis(proportion), rep(0, items))
  } else {
    parameter <- as.numeric(start)
  }
  if (length(parameter) != 2L * items) stop("start has the wrong length.", call. = FALSE)

  history <- vector("list", maxit)
  converged <- FALSE
  iterations <- 0L
  previous_objective <- Inf

  for (iteration in seq_len(maxit)) {
    iterations <- iteration
    evaluation <- evaluate_2pl_mml(
      parameter, Y, quadrature, case_weights,
      keep_posterior = TRUE
    )
    posterior <- evaluation$posterior
    new_parameter <- parameter

    for (j in seq_len(items)) {
      observed <- !is.na(Y[, j])
      weighted_posterior <- posterior[observed, , drop = FALSE] *
        case_weights[observed]
      expected_total <- colSums(weighted_posterior)
      expected_correct <- colSums(
        weighted_posterior * as.numeric(Y[observed, j])
      )
      new_parameter[c(j, items + j)] <- m_step_2pl_item(
        expected_correct, expected_total, quadrature$node,
        start = parameter[c(j, items + j)],
        discrimination_bounds = discrimination_bounds,
        intercept_bounds = intercept_bounds
      )
    }

    new_objective <- evaluate_2pl_mml(
      new_parameter, Y, quadrature, case_weights
    )$objective
    parameter_change <- max(abs(new_parameter - parameter))
    objective_change <- abs(previous_objective - new_objective)
    history[[iteration]] <- data.frame(
      iteration = iteration,
      objective = new_objective,
      parameter_change = parameter_change,
      objective_change = objective_change
    )
    parameter <- new_parameter
    if (parameter_change < tolerance && objective_change < tolerance) {
      converged <- TRUE
      break
    }
    previous_objective <- new_objective
  }

  intercept <- parameter[seq_len(items)]
  log_discrimination <- parameter[items + seq_len(items)]
  discrimination <- exp(log_discrimination)
  difficulty <- -intercept / discrimination
  out <- list(
    parameter = parameter,
    intercept = intercept,
    log_discrimination = log_discrimination,
    discrimination = discrimination,
    difficulty = difficulty,
    objective = evaluate_2pl_mml(
      parameter, Y, quadrature, case_weights
    )$objective,
    converged = converged,
    iterations = iterations,
    quadrature = quadrature
  )
  if (keep_history) out$history <- do.call(rbind, history[seq_len(iterations)])
  out
}

fit_2pl_em_patterns <- function(Y, case_weights = NULL, ...) {
  compressed <- compress_2pl_response_patterns(Y, case_weights)
  fit <- fit_2pl_em(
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

partial_newton_2pl_update <- function(Y, parameter, quadrature,
                                      step_size = 0.5,
                                      case_weights = NULL,
                                      discrimination_bounds = c(0.2, 3.0),
                                      intercept_bounds = c(-6, 6)) {
  Y <- as.matrix(Y)
  n <- nrow(Y)
  items <- ncol(Y)
  if (is.null(case_weights)) case_weights <- rep(1, n)
  evaluation <- evaluate_2pl_mml(
    parameter, Y, quadrature, case_weights,
    keep_posterior = TRUE
  )
  posterior <- evaluation$posterior
  intercept <- parameter[seq_len(items)]
  discrimination <- exp(parameter[items + seq_len(items)])

  for (j in seq_len(items)) {
    observed <- !is.na(Y[, j])
    weighted_posterior <- posterior[observed, , drop = FALSE] *
      case_weights[observed]
    expected_total <- colSums(weighted_posterior)
    expected_correct <- colSums(
      weighted_posterior * as.numeric(Y[observed, j])
    )
    eta <- intercept[j] + discrimination[j] * quadrature$node
    probability <- plogis(eta)
    residual <- expected_correct - expected_total * probability
    variance_weight <- expected_total * probability * (1 - probability)
    score <- c(
      sum(residual),
      sum(residual * quadrature$node)
    )
    information <- matrix(c(
      sum(variance_weight),
      sum(variance_weight * quadrature$node),
      sum(variance_weight * quadrature$node),
      sum(variance_weight * quadrature$node^2)
    ), 2L, 2L)
    increment <- tryCatch(solve(information, score),
                          error = function(e) c(NA_real_, NA_real_))
    if (any(!is.finite(increment))) next
    intercept[j] <- min(max(
      intercept[j] + step_size * increment[1], intercept_bounds[1]
    ), intercept_bounds[2])
    discrimination[j] <- min(max(
      discrimination[j] + step_size * increment[2],
      discrimination_bounds[1]
    ), discrimination_bounds[2])
  }
  c(intercept, log(discrimination))
}

fit_2pl_partial_em <- function(Y, case_weights = NULL, start = NULL,
                               quadrature = normal_gauss_quadrature(15L),
                               transition_threshold = 0.90,
                               subset_fraction = 0.20,
                               step_size = 0.50,
                               averaging_warmup = 30L,
                               max_stage1_iterations = 60L,
                               max_stage2_updates = 300L,
                               tolerance = 1e-6,
                               seed = 1L) {
  Y <- as.matrix(Y)
  n <- nrow(Y)
  items <- ncol(Y)
  if (is.null(case_weights)) case_weights <- rep(1, n)
  if (is.null(start)) {
    proportion <- pmin(pmax(colMeans(Y, na.rm = TRUE), 0.02), 0.98)
    parameter <- c(qlogis(proportion), rep(0, items))
  } else {
    parameter <- as.numeric(start)
  }
  if (subset_fraction <= 0 || subset_fraction > 1) {
    stop("subset_fraction must be in (0,1].", call. = FALSE)
  }

  previous_loglik <- NA_real_
  stage1_iterations <- 0L
  transition_statistic <- NA_real_
  for (iteration in seq_len(max_stage1_iterations)) {
    stage1_iterations <- iteration
    one_step <- fit_2pl_em(
      Y, case_weights = case_weights, start = parameter,
      quadrature = quadrature, maxit = 1L, tolerance = 0
    )
    parameter <- one_step$parameter
    current_loglik <- -n * evaluate_2pl_mml(
      parameter, Y, quadrature, case_weights
    )$objective
    if (is.finite(previous_loglik)) {
      improvement <- max(current_loglik - previous_loglik, 0)
      transition_statistic <- exp(-improvement)
      if (transition_statistic >= transition_threshold) break
    }
    previous_loglik <- current_loglik
  }

  subset_size <- max(10L, ceiling(subset_fraction * n))
  set.seed(seed)
  update_count <- 0L
  average_count <- 0L
  average_ca <- NULL
  previous_average <- NULL
  converged <- FALSE

  while (update_count < max_stage2_updates && !converged) {
    shuffled <- sample.int(n)
    subsets <- split(shuffled, ceiling(seq_along(shuffled) / subset_size))
    for (index in subsets) {
      update_count <- update_count + 1L
      parameter <- partial_newton_2pl_update(
        Y[index, , drop = FALSE], parameter, quadrature,
        step_size = step_size, case_weights = case_weights[index]
      )
      if (update_count > averaging_warmup) {
        current_ca <- c(
          parameter[seq_len(items)],
          exp(parameter[items + seq_len(items)])
        )
        average_count <- average_count + 1L
        if (is.null(average_ca)) {
          average_ca <- current_ca
        } else {
          average_ca <- average_ca + (current_ca - average_ca) / average_count
        }
        if (!is.null(previous_average) &&
            max(abs(average_ca - previous_average)) < tolerance) {
          converged <- TRUE
        }
        previous_average <- average_ca
        parameter <- c(
          average_ca[seq_len(items)],
          log(average_ca[items + seq_len(items)])
        )
      }
      if (update_count >= max_stage2_updates || converged) break
    }
  }

  intercept <- parameter[seq_len(items)]
  log_discrimination <- parameter[items + seq_len(items)]
  discrimination <- exp(log_discrimination)
  difficulty <- -intercept / discrimination
  list(
    parameter = parameter,
    intercept = intercept,
    log_discrimination = log_discrimination,
    discrimination = discrimination,
    difficulty = difficulty,
    objective = evaluate_2pl_mml(
      parameter, Y, quadrature, case_weights
    )$objective,
    converged = converged,
    stage1_iterations = stage1_iterations,
    transition_statistic = transition_statistic,
    stage2_updates = update_count,
    subset_fraction = subset_fraction,
    step_size = step_size,
    quadrature = quadrature
  )
}
