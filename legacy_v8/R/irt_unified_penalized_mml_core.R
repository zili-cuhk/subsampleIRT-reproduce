# Unified unidimensional 2PL/3PL marginal maximum likelihood with optional
# fixed guessing parameters. Source irt_2pl_mml_core.R before this file.
#
# The penalty is part of the declared numerical estimand. It is applied once
# to the normalized weighted log likelihood and is identical in full-data and
# inverse-probability-weighted fits.

default_3pl_penalty <- function(guessing_strength = 0.005,
                                guessing_alpha = 2.5,
                                guessing_beta = 8.5,
                                log_discrimination_strength = 0.001,
                                log_discrimination_sd = 0.5) {
  values <- c(
    guessing_strength, guessing_alpha, guessing_beta,
    log_discrimination_strength, log_discrimination_sd
  )
  if (any(!is.finite(values)) || guessing_strength < 0 ||
      guessing_alpha <= 1 || guessing_beta <= 1 ||
      log_discrimination_strength < 0 || log_discrimination_sd <= 0) {
    stop("Invalid unified-model penalty specification.", call. = FALSE)
  }
  list(
    guessing_strength = guessing_strength,
    guessing_alpha = guessing_alpha,
    guessing_beta = guessing_beta,
    log_discrimination_strength = log_discrimination_strength,
    log_discrimination_sd = log_discrimination_sd
  )
}

unified_model_spec <- function(items, free_guessing = rep(TRUE, items),
                               fixed_guessing = rep(0, items)) {
  items <- as.integer(items)
  if (length(items) != 1L || !is.finite(items) || items < 1L) {
    stop("items must be a positive integer.", call. = FALSE)
  }
  if (length(free_guessing) != items || anyNA(free_guessing)) {
    stop("free_guessing must have one complete logical value per item.",
         call. = FALSE)
  }
  free_guessing <- as.logical(free_guessing)
  if (length(fixed_guessing) != items || any(!is.finite(fixed_guessing)) ||
      any(fixed_guessing < 0) || any(fixed_guessing >= 1)) {
    stop("fixed_guessing must lie in [0,1) for every item.", call. = FALSE)
  }
  if (any(fixed_guessing[free_guessing] != 0)) {
    stop("fixed_guessing must be zero for coordinates declared free.",
         call. = FALSE)
  }
  list(
    items = items,
    free_guessing = free_guessing,
    fixed_guessing = as.numeric(fixed_guessing),
    free_index = which(free_guessing),
    guessing_count = sum(free_guessing),
    parameter_count = 2L * items + sum(free_guessing)
  )
}

parse_unified_parameter <- function(parameter, spec) {
  if (length(parameter) != spec$parameter_count) {
    stop("Unified-model parameter length differs from the specification.",
         call. = FALSE)
  }
  items <- spec$items
  intercept <- parameter[seq_len(items)]
  log_discrimination <- parameter[items + seq_len(items)]
  discrimination <- exp(log_discrimination)
  guessing <- spec$fixed_guessing
  guessing_logit <- numeric(0)
  if (spec$guessing_count) {
    guessing_logit <- parameter[2L * items + seq_len(spec$guessing_count)]
    guessing[spec$free_index] <- plogis(guessing_logit)
  }
  list(
    intercept = intercept,
    log_discrimination = log_discrimination,
    discrimination = discrimination,
    guessing_logit = guessing_logit,
    guessing = guessing,
    difficulty = -intercept / discrimination
  )
}

evaluate_unified_penalty <- function(parameter, spec, penalty,
                                     keep_hessian = FALSE) {
  parsed <- parse_unified_parameter(parameter, spec)
  gradient <- numeric(spec$parameter_count)
  diagonal_hessian <- numeric(spec$parameter_count)
  objective <- 0

  loga_index <- spec$items + seq_len(spec$items)
  if (penalty$log_discrimination_strength > 0) {
    scaled <- parsed$log_discrimination / penalty$log_discrimination_sd
    objective <- objective +
      0.5 * penalty$log_discrimination_strength * sum(scaled^2)
    gradient[loga_index] <- penalty$log_discrimination_strength *
      parsed$log_discrimination / penalty$log_discrimination_sd^2
    diagonal_hessian[loga_index] <- penalty$log_discrimination_strength /
      penalty$log_discrimination_sd^2
  }

  if (spec$guessing_count && penalty$guessing_strength > 0) {
    cvalue <- parsed$guessing[spec$free_index]
    alpha <- penalty$guessing_alpha
    beta <- penalty$guessing_beta
    gamma_index <- 2L * spec$items + seq_len(spec$guessing_count)
    objective <- objective - penalty$guessing_strength * sum(
      (alpha - 1) * log(cvalue) + (beta - 1) * log1p(-cvalue)
    )
    gradient[gamma_index] <- penalty$guessing_strength *
      ((alpha + beta - 2) * cvalue - (alpha - 1))
    diagonal_hessian[gamma_index] <- penalty$guessing_strength *
      (alpha + beta - 2) * cvalue * (1 - cvalue)
  }

  out <- list(objective = objective, gradient = gradient)
  if (keep_hessian) out$hessian <- diag(diagonal_hessian)
  out
}

evaluate_unified_mml <- function(parameter, Y, quadrature, spec,
                                 case_weights = NULL,
                                 likelihood_normalizer = NULL,
                                 penalty = default_3pl_penalty(),
                                 keep_individual_scores = FALSE,
                                 keep_posterior = FALSE) {
  Y <- as.matrix(Y)
  n <- nrow(Y)
  if (ncol(Y) != spec$items) {
    stop("Response columns differ from the model specification.", call. = FALSE)
  }
  if (!all(Y[!is.na(Y)] %in% c(0, 1))) {
    stop("Observed responses must be binary.", call. = FALSE)
  }
  if (is.null(case_weights)) case_weights <- rep(1, n)
  if (length(case_weights) != n || any(!is.finite(case_weights)) ||
      any(case_weights <= 0)) {
    stop("case_weights must be positive and finite.", call. = FALSE)
  }
  if (is.null(likelihood_normalizer)) {
    likelihood_normalizer <- sum(case_weights)
  }
  if (length(likelihood_normalizer) != 1L ||
      !is.finite(likelihood_normalizer) || likelihood_normalizer <= 0) {
    stop("likelihood_normalizer must be positive and finite.", call. = FALSE)
  }
  # A common rescaling of both quantities improves numerical stability without
  # changing the penalized criterion. In an HT final fit the caller supplies
  # r * W_N, so the penalty strength is identical to the full-data target.
  weight_scale <- mean(case_weights)
  case_weights <- case_weights / weight_scale
  likelihood_normalizer <- likelihood_normalizer / weight_scale
  parsed <- parse_unified_parameter(parameter, spec)
  items <- spec$items

  observed <- !is.na(Y)
  response <- Y
  response[!observed] <- 0
  response <- matrix(as.numeric(response), nrow = n)
  observed_numeric <- matrix(as.numeric(observed), nrow = n)
  qn <- length(quadrature$node)
  linear_predictor <- outer(quadrature$node, parsed$discrimination) +
    matrix(parsed$intercept, qn, items, byrow = TRUE)
  logistic_probability <- plogis(linear_predictor)
  guessing_matrix <- matrix(parsed$guessing, qn, items, byrow = TRUE)
  probability <- guessing_matrix + (1 - guessing_matrix) * logistic_probability
  if (any(!is.finite(probability)) || any(probability <= 0) ||
      any(probability >= 1)) {
    stop("Unified-model probabilities are numerically invalid.", call. = FALSE)
  }

  conditional_loglik <- matrix(0, n, qn)
  for (k in seq_len(qn)) {
    conditional_loglik[, k] <- rowSums(
      response * matrix(log(probability[k, ]), n, items, byrow = TRUE) +
        (observed_numeric - response) *
        matrix(log1p(-probability[k, ]), n, items, byrow = TRUE)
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
  score_guessing_logit <- matrix(0, n, spec$guessing_count)
  for (k in seq_len(qn)) {
    p <- matrix(probability[k, ], n, items, byrow = TRUE)
    qprob <- matrix(logistic_probability[k, ], n, items, byrow = TRUE)
    common <- (response - p) / (p * (1 - p)) * observed_numeric
    dp_dlinear <- matrix(1 - parsed$guessing, n, items, byrow = TRUE) *
      qprob * (1 - qprob)
    posterior_weight <- posterior[, k]
    score_intercept <- score_intercept +
      common * dp_dlinear * posterior_weight
    score_log_discrimination <- score_log_discrimination +
      common * dp_dlinear *
      matrix(parsed$discrimination * quadrature$node[k], n, items,
             byrow = TRUE) * posterior_weight
    if (spec$guessing_count) {
      free <- spec$free_index
      dp_dgamma <- (1 - qprob[, free, drop = FALSE]) *
        matrix(parsed$guessing[free] * (1 - parsed$guessing[free]),
               n, spec$guessing_count, byrow = TRUE)
      score_guessing_logit <- score_guessing_logit +
        common[, free, drop = FALSE] * dp_dgamma * posterior_weight
    }
  }
  individual_scores <- cbind(
    score_intercept, score_log_discrimination, score_guessing_logit
  )
  penalty_value <- evaluate_unified_penalty(parameter, spec, penalty)
  gradient_loglik <- colSums(individual_scores * case_weights) /
    likelihood_normalizer
  out <- list(
    objective = -sum(case_weights * marginal_loglik) / likelihood_normalizer +
      penalty_value$objective,
    gradient = -gradient_loglik + penalty_value$gradient,
    marginal_loglik = marginal_loglik,
    penalty_objective = penalty_value$objective
  )
  if (keep_individual_scores) out$individual_scores <- individual_scores
  if (keep_posterior) out$posterior <- posterior
  out
}

make_unified_mml_evaluator <- function(Y, quadrature, spec, case_weights = NULL,
                                       likelihood_normalizer = NULL,
                                       penalty = default_3pl_penalty()) {
  cache <- new.env(parent = emptyenv())
  cache$parameter <- NULL
  cache$result <- NULL
  evaluate <- function(parameter) {
    if (is.null(cache$parameter) || length(parameter) != length(cache$parameter) ||
        any(parameter != cache$parameter)) {
      cache$parameter <- parameter
      cache$result <- evaluate_unified_mml(
        parameter, Y, quadrature, spec, case_weights,
        likelihood_normalizer, penalty
      )
    }
    cache$result
  }
  list(
    fn = function(parameter) evaluate(parameter)$objective,
    gr = function(parameter) evaluate(parameter)$gradient
  )
}

fit_unified_mml <- function(Y, case_weights = NULL, start = NULL,
                            likelihood_normalizer = NULL,
                            free_guessing = rep(TRUE, ncol(Y)),
                            fixed_guessing = rep(0, ncol(Y)),
                            penalty = default_3pl_penalty(),
                            quadrature = normal_gauss_quadrature(15L),
                            maxit = 500L, reltol = 1e-8,
                            discrimination_bounds = c(0.2, 3.0),
                            intercept_bounds = c(-6, 6),
                            guessing_bounds = c(0.005, 0.40)) {
  Y <- as.matrix(Y)
  spec <- unified_model_spec(ncol(Y), free_guessing, fixed_guessing)
  if (is.null(case_weights)) case_weights <- rep(1, nrow(Y))
  if (length(case_weights) != nrow(Y) || any(!is.finite(case_weights)) ||
      any(case_weights <= 0)) {
    stop("case_weights must be positive and finite.", call. = FALSE)
  }
  if (is.null(start)) {
    proportion <- vapply(seq_len(spec$items), function(j) {
      observed <- !is.na(Y[, j])
      if (!any(observed)) return(NA_real_)
      sum(case_weights[observed] * Y[observed, j]) /
        sum(case_weights[observed])
    }, numeric(1L))
    if (any(!is.finite(proportion))) {
      stop("Every item must have an observed response.", call. = FALSE)
    }
    initial_guessing <- rep(0, spec$items)
    if (spec$guessing_count) {
      prior_mode <- (penalty$guessing_alpha - 1) /
        (penalty$guessing_alpha + penalty$guessing_beta - 2)
      initial_guessing[spec$free_index] <- prior_mode
    }
    initial_guessing[!spec$free_guessing] <-
      spec$fixed_guessing[!spec$free_guessing]
    adjusted <- (proportion - initial_guessing) / (1 - initial_guessing)
    adjusted <- pmin(pmax(adjusted, 0.02), 0.98)
    start <- c(qlogis(adjusted), rep(0, spec$items))
    if (spec$guessing_count) {
      start <- c(start, qlogis(initial_guessing[spec$free_index]))
    }
  }
  evaluator <- make_unified_mml_evaluator(
    Y, quadrature, spec, case_weights, likelihood_normalizer, penalty
  )
  lower <- c(
    rep(intercept_bounds[1], spec$items),
    rep(log(discrimination_bounds[1]), spec$items)
  )
  upper <- c(
    rep(intercept_bounds[2], spec$items),
    rep(log(discrimination_bounds[2]), spec$items)
  )
  if (spec$guessing_count) {
    lower <- c(lower, rep(qlogis(guessing_bounds[1]), spec$guessing_count))
    upper <- c(upper, rep(qlogis(guessing_bounds[2]), spec$guessing_count))
  }
  fit <- optim(
    start, evaluator$fn, evaluator$gr, method = "L-BFGS-B",
    lower = lower, upper = upper,
    control = list(maxit = maxit, factr = reltol / .Machine$double.eps)
  )
  parsed <- parse_unified_parameter(fit$par, spec)
  penalty_value <- evaluate_unified_penalty(fit$par, spec, penalty)
  c(parsed, list(
    parameter = fit$par,
    objective = fit$value,
    penalty_objective = penalty_value$objective,
    converged = fit$convergence == 0,
    convergence_code = fit$convergence,
    message = fit$message,
    counts = fit$counts,
    quadrature = quadrature,
    spec = spec,
    penalty = penalty,
    likelihood_normalizer = if (is.null(likelihood_normalizer)) {
      sum(case_weights)
    } else likelihood_normalizer,
    sampling_cache = new.env(parent = emptyenv()),
    bounds = list(
      discrimination = discrimination_bounds,
      intercept = intercept_bounds,
      guessing = guessing_bounds
    )
  ))
}

target_jacobian_unified <- function(parameter, spec,
                                    target = c("difficulty", "discrimination",
                                               "guessing", "reported_joint",
                                               "native"),
                                    target_scales = c(
                                      difficulty = 1,
                                      discrimination = 0.5,
                                      guessing = 0.1
                                    )) {
  target <- match.arg(target)
  if (length(target_scales) != 3L || any(!is.finite(target_scales)) ||
      any(target_scales <= 0)) {
    stop("target_scales must contain three positive values.", call. = FALSE)
  }
  parsed <- parse_unified_parameter(parameter, spec)
  items <- spec$items
  if (target == "native") return(diag(spec$parameter_count))
  difficulty <- matrix(0, items, spec$parameter_count)
  difficulty[cbind(seq_len(items), seq_len(items))] <-
    -1 / parsed$discrimination
  difficulty[cbind(seq_len(items), items + seq_len(items))] <-
    -parsed$difficulty
  discrimination <- matrix(0, items, spec$parameter_count)
  discrimination[cbind(seq_len(items), items + seq_len(items))] <-
    parsed$discrimination
  guessing <- matrix(0, spec$guessing_count, spec$parameter_count)
  if (spec$guessing_count) {
    guessing[cbind(
      seq_len(spec$guessing_count),
      2L * items + seq_len(spec$guessing_count)
    )] <- parsed$guessing[spec$free_index] *
      (1 - parsed$guessing[spec$free_index])
  }
  if (target == "difficulty") return(difficulty)
  if (target == "discrimination") return(discrimination)
  if (target == "guessing") {
    if (!spec$guessing_count) {
      stop("The model has no free guessing coordinates.", call. = FALSE)
    }
    return(guessing)
  }
  rbind(
    difficulty / target_scales[["difficulty"]],
    discrimination / target_scales[["discrimination"]],
    guessing / target_scales[["guessing"]]
  )
}

prepare_unified_sampling_design <- function(Y, pilot_fit,
                                            base_weights = NULL) {
  Y <- as.matrix(Y)
  n <- nrow(Y)
  if (is.null(base_weights)) base_weights <- rep(1, n)
  if (length(base_weights) != n || any(!is.finite(base_weights)) ||
      any(base_weights <= 0)) {
    stop("base_weights must be positive and finite.", call. = FALSE)
  }
  evaluation <- evaluate_unified_mml(
    pilot_fit$parameter, Y, pilot_fit$quadrature, pilot_fit$spec,
    penalty = pilot_fit$penalty, keep_individual_scores = TRUE
  )
  weighted_scores <- sweep(
    evaluation$individual_scores, 1L, sqrt(base_weights), "*"
  )
  information <- crossprod(weighted_scores) / sum(base_weights)
  information <- information + evaluate_unified_penalty(
    pilot_fit$parameter, pilot_fit$spec, pilot_fit$penalty,
    keep_hessian = TRUE
  )$hessian
  information <- (information + t(information)) / 2
  inverse_information <- tryCatch(solve(information), error = function(e) NULL)
  if (is.null(inverse_information) || any(!is.finite(inverse_information))) {
    stop("Penalized pilot information is singular.", call. = FALSE)
  }
  list(
    n = n,
    base_weights = base_weights,
    individual_scores = evaluation$individual_scores,
    inverse_information = inverse_information
  )
}

sampling_probabilities_unified_from_design <- function(
    design, pilot_fit,
    target = c("difficulty", "discrimination", "guessing",
               "reported_joint", "native"),
    floor_mixture = 0.10, strata = NULL,
    target_scales = c(difficulty = 1, discrimination = 0.5, guessing = 0.1)) {
  target <- match.arg(target)
  if (floor_mixture < 0 || floor_mixture >= 1) {
    stop("floor_mixture must lie in [0,1).", call. = FALSE)
  }
  G <- target_jacobian_unified(
    pilot_fit$parameter, pilot_fit$spec, target, target_scales
  )
  estimating_contribution <- sweep(
    design$individual_scores, 1L, design$base_weights, "*"
  )
  influence <- estimating_contribution %*%
    design$inverse_information %*% t(G)
  raw <- sqrt(rowSums(influence^2))
  if (!is.finite(sum(raw)) || sum(raw) <= 0) {
    stop("Degenerate unified-model sampling scores.", call. = FALSE)
  }
  constrained_sampling_probabilities_2pl(
    raw, strata = strata, base_weights = design$base_weights,
    lower_bound = floor_mixture / design$n
  )
}

sampling_probabilities_unified <- function(
    Y, pilot_fit,
    target = c("difficulty", "discrimination", "guessing",
               "reported_joint", "native"),
    floor_mixture = 0.10, strata = NULL, base_weights = NULL,
    target_scales = c(difficulty = 1, discrimination = 0.5, guessing = 0.1)) {
  target <- match.arg(target)
  Y <- as.matrix(Y)
  n <- nrow(Y)
  if (is.null(base_weights)) base_weights <- rep(1, n)
  signature <- c(
    n = n, p = ncol(Y), weight_sum = sum(base_weights),
    weight_square_sum = sum(base_weights^2)
  )
  cache <- pilot_fit$sampling_cache
  cache_valid <- is.environment(cache) &&
    exists("signature", envir = cache, inherits = FALSE) &&
    identical(cache$signature, signature)
  if (cache_valid) {
    design <- cache$design
  } else {
    design <- prepare_unified_sampling_design(Y, pilot_fit, base_weights)
    if (is.environment(cache)) {
      cache$signature <- signature
      cache$design <- design
    }
  }
  sampling_probabilities_unified_from_design(
    design, pilot_fit, target = target, floor_mixture = floor_mixture,
    strata = strata, target_scales = target_scales
  )
}

estimate_unified_subsampling_covariance <- function(
    sampled_Y, final_fit, sampled_probability, full_n,
    target = c("difficulty", "discrimination", "guessing",
               "reported_joint", "native"),
    sampled_base_weights = NULL, full_weight_sum = NULL,
    target_scales = c(difficulty = 1, discrimination = 0.5, guessing = 0.1)) {
  target <- match.arg(target)
  sampled_Y <- as.matrix(sampled_Y)
  m <- nrow(sampled_Y)
  if (length(sampled_probability) != m ||
      any(!is.finite(sampled_probability)) || any(sampled_probability <= 0)) {
    stop("Invalid sampled probabilities for unified covariance.", call. = FALSE)
  }
  if (is.null(sampled_base_weights)) sampled_base_weights <- rep(1, m)
  if (length(sampled_base_weights) != m ||
      any(!is.finite(sampled_base_weights)) || any(sampled_base_weights <= 0)) {
    stop("Invalid sampled base weights for unified covariance.", call. = FALSE)
  }
  if (is.null(full_weight_sum)) full_weight_sum <- full_n
  case_weights <- sampled_base_weights / sampled_probability
  evaluator <- make_unified_mml_evaluator(
    sampled_Y, final_fit$quadrature, final_fit$spec,
    case_weights, m * full_weight_sum, final_fit$penalty
  )
  bread <- optimHess(final_fit$parameter, evaluator$fn, evaluator$gr)
  bread <- (bread + t(bread)) / 2
  inverse_bread <- tryCatch(solve(bread), error = function(e) NULL)
  if (is.null(inverse_bread) || any(!is.finite(inverse_bread))) {
    stop("Singular penalized information in unified covariance.", call. = FALSE)
  }
  score <- evaluate_unified_mml(
    final_fit$parameter, sampled_Y, final_fit$quadrature, final_fit$spec,
    penalty = final_fit$penalty, keep_individual_scores = TRUE
  )$individual_scores
  weighted_score <- sweep(score, 1L, sampled_base_weights, "*")
  weighted_score <- sweep(weighted_score, 1L, sampled_probability, "/")
  centered_score <- sweep(weighted_score, 2L, colMeans(weighted_score), "-")
  meat <- crossprod(centered_score) /
    (m * (m - 1L) * full_weight_sum^2)
  covariance_parameter <- inverse_bread %*% meat %*% inverse_bread
  G <- target_jacobian_unified(
    final_fit$parameter, final_fit$spec, target, target_scales
  )
  covariance_target <- G %*% covariance_parameter %*% t(G)
  covariance_target <- (covariance_target + t(covariance_target)) / 2
  eigenvalues <- eigen(covariance_target, symmetric = TRUE,
                       only.values = TRUE)$values
  list(
    covariance_parameter = covariance_parameter,
    covariance_target = covariance_target,
    standard_error_target = sqrt(pmax(diag(covariance_target), 0)),
    minimum_eigenvalue = min(eigenvalues),
    bread = bread,
    meat = meat
  )
}

unified_boundary_count <- function(fit, tolerance = 1e-5) {
  if (!isTRUE(fit$converged)) return(NA_integer_)
  count <- sum(
    abs(fit$intercept - fit$bounds$intercept[1]) <= tolerance |
      abs(fit$intercept - fit$bounds$intercept[2]) <= tolerance
  ) + sum(
    abs(fit$discrimination - fit$bounds$discrimination[1]) <= tolerance |
      abs(fit$discrimination - fit$bounds$discrimination[2]) <= tolerance
  )
  if (fit$spec$guessing_count) {
    free_guessing <- fit$guessing[fit$spec$free_index]
    count <- count + sum(
      abs(free_guessing - fit$bounds$guessing[1]) <= tolerance |
        abs(free_guessing - fit$bounds$guessing[2]) <= tolerance
    )
  }
  as.integer(count)
}

simulate_unified_irt <- function(n, difficulty, discrimination, guessing,
                                 missing_probability = 0) {
  items <- length(difficulty)
  if (length(discrimination) != items || length(guessing) != items ||
      any(guessing < 0) || any(guessing >= 1)) {
    stop("Unified simulation parameter lengths or guessing values differ.",
         call. = FALSE)
  }
  theta <- rnorm(n)
  logistic_probability <- plogis(
    outer(theta, discrimination) -
      matrix(discrimination * difficulty, n, items, byrow = TRUE)
  )
  probability <- matrix(guessing, n, items, byrow = TRUE) +
    (1 - matrix(guessing, n, items, byrow = TRUE)) * logistic_probability
  Y <- matrix(rbinom(n * items, 1, probability), n, items)
  if (missing_probability > 0) {
    missing <- matrix(runif(n * items) < missing_probability, n, items)
    Y[missing] <- NA
  }
  Y
}
