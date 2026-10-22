# Checkpointed fixed-full-data coverage validation for J=20 complete data.
# Pilot is design-only; estimation and sandwich variance use the independent
# second-stage sample. Results target the fixed full-data MML estimate.

script_arg <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", script_arg, value = TRUE)
script_path <- if (length(file_arg)) sub("^--file=", "", file_arg[1]) else getwd()
root <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)
source(file.path(root, "R", "irt_2pl_mml_core.R"))

grid_dir <- file.path(root, "validation", "output", "2pl_checkpoint_grid")
output_dir <- file.path(root, "validation", "output", "2pl_variance_checkpoint")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
data_bundle <- readRDS(file.path(grid_dir, "J20_complete_data.rds"))
full_record <- readRDS(file.path(grid_dir, "J20_complete_full_fit.rds"))
Y <- data_bundle$Y
full_fit <- full_record$fit
quadrature <- normal_gauss_quadrature(11L)
methods <- c("uniform", "target_optimal")
reps <- 20L
r0 <- 1200L
r <- 2500L
max_new_tasks <- as.integer(Sys.getenv("AO_MAX_NEW_TASKS", "4"))
raw_path <- file.path(output_dir, "itemwise_results.csv")
existing <- if (file.exists(raw_path)) read.csv(raw_path) else data.frame()
new_count <- 0L

for (replication in seq_len(reps)) {
  for (method in methods) {
    done <- nrow(existing) > 0L && any(
      existing$replication == replication & existing$method == method
    )
    if (done) next
    if (new_count >= max_new_tasks) break
    set.seed(20260901L + 1000L * replication + match(method, methods))
    elapsed <- system.time(fit <- fit_2pl_mml_two_stage(
      Y, r0 = r0, r = r, method = method,
      target = "difficulty", floor_mixture = 0.10,
      quadrature = quadrature, compute_variance = TRUE
    ))["elapsed"]
    if (!fit$converged) stop("Variance fit failed.")
    row <- data.frame(
      replication = replication,
      method = method,
      item = seq_len(ncol(Y)),
      estimate = fit$difficulty,
      full_target = full_fit$difficulty,
      standard_error = fit$standard_error_target,
      covered = abs(fit$difficulty - full_fit$difficulty) <=
        1.96 * fit$standard_error_target,
      elapsed_seconds = as.numeric(elapsed)
    )
    existing <- rbind(existing, row)
    write.csv(existing, raw_path, row.names = FALSE)
    new_count <- new_count + 1L
    message("Completed variance replication=", replication,
            ", method=", method, ", new tasks=", new_count)
  }
  if (new_count >= max_new_tasks) break
}

if (nrow(existing) > 0L) {
  by_method <- do.call(rbind, lapply(split(existing, existing$method), function(x) {
    replication_count <- length(unique(x$replication))
    item_groups <- split(x, x$item)
    empirical_se <- vapply(item_groups, function(z) sd(z$estimate), numeric(1))
    estimated_se <- vapply(
      item_groups, function(z) sqrt(mean(z$standard_error^2)), numeric(1)
    )
    data.frame(
      method = x$method[1],
      completed_replications = replication_count,
      intervals = nrow(x),
      coverage = mean(x$covered),
      mean_empirical_se = mean(empirical_se),
      mean_root_estimated_variance = mean(estimated_se),
      ese_to_ase_ratio = mean(empirical_se) / mean(estimated_se),
      median_elapsed_seconds = median(x$elapsed_seconds)
    )
  }))
  rownames(by_method) <- NULL
  write.csv(by_method, file.path(output_dir, "interim_summary.csv"), row.names = FALSE)
  print(by_method)
}
message("New variance tasks completed: ", new_count)
