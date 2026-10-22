# Reduced feasibility validation for target-aware 2PL-MML subsampling.
# Not a formal simulation.

script_arg <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", script_arg, value = TRUE)
script_path <- if (length(file_arg)) sub("^--file=", "", file_arg[1]) else getwd()
root <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)
source(file.path(root, "R", "irt_2pl_mml_core.R"))
output_dir <- file.path(root, "validation", "output")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

set.seed(20260714)
quadrature <- normal_gauss_quadrature(11L)
quadrature_checks <- c(
  weight_sum = sum(quadrature$weight),
  mean = sum(quadrature$weight * quadrature$node),
  variance = sum(quadrature$weight * quadrature$node^2)
)

n <- 3000L
items <- 6L
difficulty_true <- seq(-1.2, 1.2, length.out = items)
discrimination_true <- seq(0.75, 1.35, length.out = items)
Y <- simulate_2pl(n, difficulty_true, discrimination_true)

proportion <- pmin(pmax(colMeans(Y), 0.02), 0.98)
parameter_check <- c(qlogis(proportion), rep(0, items))
analytic <- evaluate_2pl_mml(parameter_check, Y, quadrature)$gradient
epsilon <- 1e-6
numeric <- numeric(length(parameter_check))
for (k in seq_along(parameter_check)) {
  direction <- rep(0, length(parameter_check))
  direction[k] <- epsilon
  plus <- evaluate_2pl_mml(parameter_check + direction, Y, quadrature)$objective
  minus <- evaluate_2pl_mml(parameter_check - direction, Y, quadrature)$objective
  numeric[k] <- (plus - minus) / (2 * epsilon)
}
gradient_error <- max(abs(analytic - numeric))

full_time <- system.time(full_fit <- fit_2pl_mml(
  Y, quadrature = quadrature
))["elapsed"]
if (!full_fit$converged) stop("Full 2PL MML fit failed: ", full_fit$message)

methods <- c("uniform", "target_optimal")
replications <- 20L
rows <- list()
item_rows <- list()
counter <- 1L
for (method in methods) {
  for (b in seq_len(replications)) {
    elapsed <- system.time(fit <- tryCatch(
      fit_2pl_mml_two_stage(
        Y, r0 = 400L, r = 1000L, method = method,
        target = "difficulty", quadrature = quadrature
      ),
      error = function(e) list(converged = FALSE, message = conditionMessage(e))
    ))["elapsed"]
    rows[[counter]] <- data.frame(
      method = method,
      replication = b,
      converged = isTRUE(fit$converged),
      difficulty_squared_error_full = if (isTRUE(fit$converged)) {
        sum((fit$difficulty - full_fit$difficulty)^2)
      } else NA_real_,
      discrimination_squared_error_full = if (isTRUE(fit$converged)) {
        sum((fit$discrimination - full_fit$discrimination)^2)
      } else NA_real_,
      elapsed_seconds = as.numeric(elapsed),
      message = if (is.null(fit$message)) "" else fit$message
    )
    if (isTRUE(fit$converged)) {
      item_rows[[counter]] <- data.frame(
        method = method,
        replication = b,
        item = seq_len(items),
        estimate = fit$difficulty,
        standard_error = fit$standard_error_target,
        full_target = full_fit$difficulty,
        covered_full = abs(fit$difficulty - full_fit$difficulty) <=
          1.96 * fit$standard_error_target
      )
    }
    counter <- counter + 1L
  }
}
raw <- do.call(rbind, rows)
item_raw <- do.call(rbind, item_rows)
summary <- do.call(rbind, lapply(split(raw, raw$method), function(x) data.frame(
  method = x$method[1],
  attempted = nrow(x),
  converged = sum(x$converged),
  failure_rate = mean(!x$converged),
  mean_difficulty_squared_error_full = mean(
    x$difficulty_squared_error_full, na.rm = TRUE
  ),
  median_difficulty_squared_error_full = median(
    x$difficulty_squared_error_full, na.rm = TRUE
  ),
  mean_discrimination_squared_error_full = mean(
    x$discrimination_squared_error_full, na.rm = TRUE
  ),
  median_elapsed_seconds = median(x$elapsed_seconds),
  mean_itemwise_coverage_full = mean(
    item_raw$covered_full[item_raw$method == x$method[1]]
  )
)))
rownames(summary) <- NULL

checks <- data.frame(
  check = c(
    "quadrature_weight_sum_error",
    "quadrature_mean_abs_error",
    "quadrature_variance_error",
    "analytic_gradient_max_abs_error",
    "full_fit_converged",
    "full_fit_seconds",
    "full_difficulty_squared_error_true",
    "full_discrimination_squared_error_true"
  ),
  value = c(
    abs(quadrature_checks["weight_sum"] - 1),
    abs(quadrature_checks["mean"]),
    abs(quadrature_checks["variance"] - 1),
    gradient_error,
    as.numeric(full_fit$converged),
    as.numeric(full_time),
    sum((full_fit$difficulty - difficulty_true)^2),
    sum((full_fit$discrimination - discrimination_true)^2)
  )
)

write.csv(checks, file.path(output_dir, "2pl_mml_numerical_checks.csv"), row.names = FALSE)
write.csv(raw, file.path(output_dir, "2pl_mml_subsampling_raw.csv"), row.names = FALSE)
write.csv(item_raw, file.path(output_dir, "2pl_mml_itemwise_raw.csv"), row.names = FALSE)
write.csv(summary, file.path(output_dir, "2pl_mml_subsampling_summary.csv"), row.names = FALSE)
print(checks)
print(summary)

if (max(checks$value[1:3]) > 1e-10) stop("Quadrature check failed.")
if (gradient_error > 1e-5) stop("2PL marginal gradient check failed.")
if (any(summary$failure_rate > 0.10)) stop("2PL subsampling failure rate exceeds 10%.")
message("Reduced 2PL-MML validation written to: ", output_dir)
