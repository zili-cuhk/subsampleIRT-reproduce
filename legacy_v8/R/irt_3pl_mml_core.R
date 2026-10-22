# Numerical unidimensional 3PL MML used only for the prespecified feasibility
# gate. The main 2PL implementation remains unchanged.

evaluate_3pl_mml <- function(parameter, Y, quadrature, case_weights = NULL,
                             keep_individual_scores = FALSE) {
  Y <- as.matrix(Y)
  n <- nrow(Y)
  items <- ncol(Y)
  if (length(parameter) != 3L * items) stop("3PL parameter length differs.")
  if (!all(Y[!is.na(Y)] %in% c(0, 1))) stop("Observed responses must be binary.")
  if (is.null(case_weights)) case_weights <- rep(1, n)
  if (length(case_weights) != n || any(!is.finite(case_weights)) ||
      any(case_weights <= 0)) stop("case_weights must be positive and finite.")
  case_weights <- case_weights / mean(case_weights)

  intercept <- parameter[seq_len(items)]
  log_discrimination <- parameter[items + seq_len(items)]
  guessing_logit <- parameter[2L * items + seq_len(items)]
  discrimination <- exp(log_discrimination)
  guessing <- plogis(guessing_logit)
  observed <- !is.na(Y)
  response <- Y
  response[!observed] <- 0
  response <- matrix(as.numeric(response), nrow = n)
  observed_numeric <- matrix(as.numeric(observed), nrow = n)

  qn <- length(quadrature$node)
  linear_predictor <- outer(quadrature$node, discrimination) +
    matrix(intercept, qn, items, byrow = TRUE)
  two_pl_probability <- plogis(linear_predictor)
  probability <- matrix(guessing, qn, items, byrow = TRUE) +
    (1 - matrix(guessing, qn, items, byrow = TRUE)) * two_pl_probability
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
  score_guessing_logit <- matrix(0, n, items)
  for (k in seq_len(qn)) {
    p <- matrix(probability[k, ], n, items, byrow = TRUE)
    qprob <- matrix(two_pl_probability[k, ], n, items, byrow = TRUE)
    common <- (response - p) / (p * (1 - p)) * observed_numeric
    dp_dlinear <- matrix(1 - guessing, n, items, byrow = TRUE) *
      qprob * (1 - qprob)
    dp_dguessing_logit <- (1 - qprob) *
      matrix(guessing * (1 - guessing), n, items, byrow = TRUE)
    posterior_weight <- posterior[, k]
    score_intercept <- score_intercept +
      common * dp_dlinear * posterior_weight
    score_log_discrimination <- score_log_discrimination +
      common * dp_dlinear *
      matrix(discrimination * quadrature$node[k], n, items, byrow = TRUE) *
      posterior_weight
    score_guessing_logit <- score_guessing_logit +
      common * dp_dguessing_logit * posterior_weight
  }
  individual_scores <- cbind(
    score_intercept, score_log_discrimination, score_guessing_logit
  )
  weight_sum <- sum(case_weights)
  gradient_loglik <- colSums(individual_scores * case_weights) / weight_sum
  out <- list(
    objective = -sum(case_weights * marginal_loglik) / weight_sum,
    gradient = -gradient_loglik,
    marginal_loglik = marginal_loglik
  )
  if (keep_individual_scores) out$individual_scores <- individual_scores
  out
}

make_3pl_mml_evaluator <- function(Y, quadrature, case_weights = NULL) {
  cache <- new.env(parent = emptyenv())
  cache$parameter <- NULL
  cache$result <- NULL
  evaluate <- function(parameter) {
    if (is.null(cache$parameter) || length(parameter) != length(cache$parameter) ||
        any(parameter != cache$parameter)) {
      cache$parameter <- parameter
      cache$result <- evaluate_3pl_mml(parameter, Y, quadrature, case_weights)
    }
    cache$result
  }
  list(
    fn = function(parameter) evaluate(parameter)$objective,
    gr = function(parameter) evaluate(parameter)$gradient
  )
}

fit_3pl_mml <- function(Y, case_weights = NULL, start = NULL,
                        quadrature = normal_gauss_quadrature(15L),
                        maxit = 350L, reltol = 1e-8,
                        discrimination_bounds = c(0.2, 3.0),
                        intercept_bounds = c(-6, 6),
                        guessing_bounds = c(0.01, 0.35)) {
  Y <- as.matrix(Y)
  items <- ncol(Y)
  if (is.null(case_weights)) case_weights <- rep(1, nrow(Y))
  if (is.null(start)) {
    proportion <- vapply(seq_len(items), function(j) {
      observed <- !is.na(Y[, j])
      sum(case_weights[observed] * Y[observed, j]) /
        sum(case_weights[observed])
    }, numeric(1L))
    initial_guessing <- 0.15
    adjusted <- (proportion - initial_guessing) / (1 - initial_guessing)
    adjusted <- pmin(pmax(adjusted, 0.02), 0.98)
    start <- c(
      qlogis(adjusted), rep(0, items), rep(qlogis(initial_guessing), items)
    )
  }
  evaluator <- make_3pl_mml_evaluator(Y, quadrature, case_weights)
  lower <- c(
    rep(intercept_bounds[1], items),
    rep(log(discrimination_bounds[1]), items),
    rep(qlogis(guessing_bounds[1]), items)
  )
  upper <- c(
    rep(intercept_bounds[2], items),
    rep(log(discrimination_bounds[2]), items),
    rep(qlogis(guessing_bounds[2]), items)
  )
  fit <- optim(
    start, evaluator$fn, evaluator$gr, method = "L-BFGS-B",
    lower = lower, upper = upper,
    control = list(maxit = maxit, factr = reltol / .Machine$double.eps)
  )
  intercept <- fit$par[seq_len(items)]
  log_discrimination <- fit$par[items + seq_len(items)]
  guessing_logit <- fit$par[2L * items + seq_len(items)]
  discrimination <- exp(log_discrimination)
  guessing <- plogis(guessing_logit)
  list(
    parameter = fit$par, intercept = intercept,
    log_discrimination = log_discrimination,
    discrimination = discrimination,
    guessing_logit = guessing_logit, guessing = guessing,
    difficulty = -intercept / discrimination,
    objective = fit$value, converged = fit$convergence == 0,
    convergence_code = fit$convergence, message = fit$message,
    counts = fit$counts, quadrature = quadrature
  )
}

target_jacobian_3pl <- function(parameter, target = c("difficulty", "native")) {
  target <- match.arg(target)
  items <- length(parameter) / 3L
  if (target == "native") return(diag(3L * items))
  intercept <- parameter[seq_len(items)]
  discrimination <- exp(parameter[items + seq_len(items)])
  difficulty <- -intercept / discrimination
  G <- matrix(0, items, 3L * items)
  G[cbind(seq_len(items), seq_len(items))] <- -1 / discrimination
  G[cbind(seq_len(items), items + seq_len(items))] <- -difficulty
  G
}

sampling_probabilities_3pl <- function(Y, pilot_fit,
                                       target = c("difficulty", "native"),
                                       lower_bound = 0, strata = NULL,
                                       base_weights = NULL) {
  target <- match.arg(target)
  Y <- as.matrix(Y)
  n <- nrow(Y)
  if (is.null(base_weights)) base_weights <- rep(1, n)
  evaluation <- evaluate_3pl_mml(
    pilot_fit$parameter, Y, pilot_fit$quadrature,
    keep_individual_scores = TRUE
  )
  weighted_scores <- sweep(
    evaluation$individual_scores, 1L, sqrt(base_weights), "*"
  )
  information <- crossprod(weighted_scores) / sum(base_weights)
  inverse_information <- tryCatch(solve(information), error = function(e) NULL)
  if (is.null(inverse_information)) stop("Pilot 3PL information is singular.")
  G <- target_jacobian_3pl(pilot_fit$parameter, target)
  estimating_contribution <- sweep(
    evaluation$individual_scores, 1L, base_weights, "*"
  )
  influence <- estimating_contribution %*% inverse_information %*% t(G)
  raw <- sqrt(rowSums(influence^2))
  constrained_sampling_probabilities_2pl(
    raw, strata = strata, base_weights = base_weights,
    lower_bound = lower_bound
  )
}

simulate_3pl <- function(n, difficulty, discrimination, guessing) {
  items <- length(difficulty)
  if (length(discrimination) != items || length(guessing) != items) {
    stop("3PL parameter lengths differ.")
  }
  theta <- rnorm(n)
  two_pl <- plogis(
    outer(theta, discrimination) -
      matrix(discrimination * difficulty, n, items, byrow = TRUE)
  )
  probability <- matrix(guessing, n, items, byrow = TRUE) +
    (1 - matrix(guessing, n, items, byrow = TRUE)) * two_pl
  matrix(rbinom(n * items, 1, probability), n, items)
}
