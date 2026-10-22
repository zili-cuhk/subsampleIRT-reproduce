# Reduced validation run for the Rasch-CML reconstruction.
# These outputs are debugging evidence, not formal manuscript results.

script_arg <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", script_arg, value = TRUE)
script_path <- if (length(file_arg)) sub("^--file=", "", file_arg[1]) else getwd()
root <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)
source(file.path(root, "R", "rasch_cml_core.R"))

output_dir <- file.path(root, "validation", "output")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

set.seed(20260712)
n <- 5000L
items <- 8L
delta_true <- seq(-1.4, 1.4, length.out = items)
delta_true <- delta_true - mean(delta_true)
patterns <- rasch_patterns(items)
Y <- simulate_rasch(n, delta_true)

# Dynamic-programming moments must agree with independent response-pattern
# enumeration before the scalable engine is used for fitting.
delta_cache_check <- seq(-0.7, 0.7, length.out = items)
enum_cache <- rasch_conditional_cache_enumeration(delta_cache_check, patterns)
dp_cache <- rasch_conditional_cache_dp(delta_cache_check)
cache_mu_error <- max(abs(enum_cache$mu - dp_cache$mu))
cache_covariance_error <- max(vapply(seq_len(items + 1L), function(s) {
  max(abs(enum_cache$covariance[[s]] - dp_cache$covariance[[s]]))
}, numeric(1)))
cache_log_normalizer_error <- max(abs(
  enum_cache$log_normalizer - dp_cache$log_normalizer
))

# Analytic score check against a central finite difference of the constrained
# conditional log likelihood.
C <- rasch_constraint_matrix(items)
alpha_check <- seq(-0.2, 0.2, length.out = items - 1L)
delta_check <- drop(C %*% alpha_check)
comp_check <- rasch_cml_components(Y, delta_check)
analytic_gradient <- drop(crossprod(C, comp_check$score))
epsilon <- 1e-6
numeric_gradient <- numeric(items - 1L)
numeric_information <- matrix(0, items - 1L, items - 1L)
for (k in seq_len(items - 1L)) {
  direction <- rep(0, items - 1L)
  direction[k] <- epsilon
  plus_comp <- rasch_cml_components(
    Y, drop(C %*% (alpha_check + direction))
  )
  minus_comp <- rasch_cml_components(
    Y, drop(C %*% (alpha_check - direction))
  )
  numeric_gradient[k] <- (plus_comp$loglik - minus_comp$loglik) / (2 * epsilon)
  plus_gradient <- drop(crossprod(C, plus_comp$score))
  minus_gradient <- drop(crossprod(C, minus_comp$score))
  numeric_information[, k] <- -(plus_gradient - minus_gradient) / (2 * epsilon)
}
gradient_error <- max(abs(analytic_gradient - numeric_gradient))
analytic_information <- crossprod(C, comp_check$information %*% C)
information_error <- max(abs(analytic_information - numeric_information))

full_fit <- fit_rasch_cml(Y)
if (!full_fit$converged) stop("Full CML validation fit failed: ", full_fit$reason)
full_fit_aggregated <- fit_rasch_cml_aggregated(Y = Y)
if (!full_fit_aggregated$converged) {
  stop("Aggregated CML validation fit failed: ", full_fit_aggregated$reason)
}
full_aggregation_delta_error <- max(abs(
  full_fit$delta - full_fit_aggregated$delta
))
full_fit_enumeration <- fit_rasch_cml(Y, patterns = patterns)
if (!full_fit_enumeration$converged) {
  stop("Enumeration CML validation fit failed: ", full_fit_enumeration$reason)
}
full_engine_delta_error <- max(abs(
  full_fit$delta - full_fit_enumeration$delta
))

methods <- c("uniform", "score_norm", "mmse")
replications <- 60L
r0 <- 100L
r <- 500L
rows <- vector("list", length(methods) * replications)
item_rows <- vector("list", length(methods) * replications)
counter <- 1L

for (method in methods) {
  for (b in seq_len(replications)) {
    fit <- tryCatch(
      fit_rasch_cml_two_stage(Y, r0, r, method),
      error = function(e) list(converged = FALSE, reason = conditionMessage(e))
    )
    if (isTRUE(fit$converged)) {
      rows[[counter]] <- data.frame(
        method = method,
        replication = b,
        converged = TRUE,
        squared_error_full = sum((fit$delta - full_fit$delta)^2),
        squared_error_true = sum((fit$delta - delta_true)^2),
        score_max = fit$score_max,
        min_probability = fit$min_probability,
        max_probability = fit$max_probability,
        effective_probability_n = fit$effective_probability_n,
        reason = fit$reason
      )
      item_rows[[counter]] <- data.frame(
        method = method,
        replication = b,
        item = seq_len(items),
        estimate = fit$delta,
        standard_error = fit$standard_error_delta,
        full_target = full_fit$delta,
        true_delta = delta_true,
        covered_full = abs(fit$delta - full_fit$delta) <=
          1.96 * fit$standard_error_delta
      )
    } else {
      rows[[counter]] <- data.frame(
        method = method,
        replication = b,
        converged = FALSE,
        squared_error_full = NA_real_,
        squared_error_true = NA_real_,
        score_max = NA_real_,
        min_probability = NA_real_,
        max_probability = NA_real_,
        effective_probability_n = NA_real_,
        reason = fit$reason
      )
      item_rows[[counter]] <- NULL
    }
    counter <- counter + 1L
  }
}

raw <- do.call(rbind, rows)
item_raw <- do.call(rbind, item_rows)
item_summary <- do.call(rbind, lapply(
  split(item_raw, interaction(item_raw$method, item_raw$item, drop = TRUE)),
  function(x) data.frame(
    method = x$method[1],
    item = x$item[1],
    empirical_se = sd(x$estimate),
    root_mean_estimated_variance = sqrt(mean(x$standard_error^2)),
    coverage_full = mean(x$covered_full)
  )
))
rownames(item_summary) <- NULL
summary <- do.call(rbind, lapply(split(raw, raw$method), function(x) {
  coverage_subset <- item_raw[item_raw$method == x$method[1], ]
  data.frame(
    method = x$method[1],
    attempted = nrow(x),
    converged = sum(x$converged),
    failure_rate = mean(!x$converged),
    mean_squared_error_full = mean(x$squared_error_full, na.rm = TRUE),
    median_squared_error_full = median(x$squared_error_full, na.rm = TRUE),
    mean_squared_error_true = mean(x$squared_error_true, na.rm = TRUE),
    mean_effective_probability_n = mean(x$effective_probability_n, na.rm = TRUE),
    mean_itemwise_coverage_full = mean(coverage_subset$covered_full)
  )
}))
rownames(summary) <- NULL

checks <- data.frame(
  check = c(
    "dp_vs_enumeration_mu_max_abs_error",
    "dp_vs_enumeration_covariance_max_abs_error",
    "dp_vs_enumeration_log_normalizer_max_abs_error",
    "analytic_gradient_max_abs_error",
    "analytic_information_max_abs_error",
    "dp_vs_enumeration_full_delta_max_abs_error",
    "row_vs_aggregated_full_delta_max_abs_error",
    "full_fit_converged",
    "full_fit_constraint_abs_sum",
    "full_fit_max_reduced_score",
    "full_fit_squared_error_true"
  ),
  value = c(
    cache_mu_error,
    cache_covariance_error,
    cache_log_normalizer_error,
    gradient_error,
    information_error,
    full_engine_delta_error,
    full_aggregation_delta_error,
    as.numeric(full_fit$converged),
    abs(full_fit$constraint_sum),
    full_fit$score_max,
    sum((full_fit$delta - delta_true)^2)
  )
)

write.csv(raw, file.path(output_dir, "prototype_subsampling_raw.csv"), row.names = FALSE)
write.csv(item_raw, file.path(output_dir, "prototype_itemwise_raw.csv"), row.names = FALSE)
write.csv(item_summary, file.path(output_dir, "prototype_itemwise_summary.csv"), row.names = FALSE)
write.csv(summary, file.path(output_dir, "prototype_subsampling_summary.csv"), row.names = FALSE)
write.csv(checks, file.path(output_dir, "prototype_numerical_checks.csv"), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(output_dir, "sessionInfo.txt"))

print(checks)
print(summary)
print(item_summary)

if (cache_mu_error > 1e-10) stop("DP mean cache check failed.")
if (cache_covariance_error > 1e-10) stop("DP covariance cache check failed.")
if (cache_log_normalizer_error > 1e-10) stop("DP normalizer check failed.")
if (gradient_error > 1e-4) stop("Analytic gradient check failed.")
if (information_error > 1e-4) stop("Analytic information check failed.")
if (full_engine_delta_error > 1e-8) stop("DP/enumeration fit comparison failed.")
if (full_aggregation_delta_error > 1e-8) stop("Row/aggregated fit comparison failed.")
if (abs(full_fit$constraint_sum) > 1e-10) stop("Identification constraint check failed.")
if (full_fit$score_max > 1e-5) stop("Full-fit score check failed.")
if (any(summary$failure_rate > 0.10)) stop("Subsampling failure rate exceeds 10%.")

message("Validation outputs written to: ", output_dir)
