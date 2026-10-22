#!/usr/bin/env Rscript

script_arg <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", script_arg, value = TRUE)
script_path <- if (length(file_arg)) sub("^--file=", "", file_arg[1]) else getwd()
root <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)
source(file.path(root, "R", "irt_2pl_mml_core.R"))

data_path <- file.path(
  root, "real_data_audit", "output", "pisa2022_aus_math_analysis.rds"
)
output_dir <- file.path(root, "real_data_audit", "output", "application_all_items")
fit_dir <- file.path(output_dir, "fits")
dir.create(fit_dir, recursive = TRUE, showWarnings = FALSE)
if (!file.exists(data_path)) stop("Run prepare_pisa2022_aus_math.R first.")
analysis <- readRDS(data_path)

max_new_tasks <- as.integer(Sys.getenv("AO_MAX_NEW_TASKS", "1"))
if (!is.finite(max_new_tasks) || max_new_tasks < 1L) {
  stop("AO_MAX_NEW_TASKS must be a positive integer.")
}

quadrature_nodes <- 11L
quadrature <- normal_gauss_quadrature(quadrature_nodes)
r0 <- 2500L
r <- 5000L
floor_mixture <- 0.10
seed_base <- 202620260L

full_configs <- data.frame(
  fit_id = c("primary_weighted", "primary_unweighted", "missing_weighted"),
  coding = c("primary", "primary", "all_noncredit_missing"),
  weighting = c("senate", "unweighted", "senate"),
  stringsAsFactors = FALSE
)
subsample_configs <- rbind(
  expand.grid(
    coding = "primary",
    design = c("target_optimal", "uniform"),
    replicate = seq_len(5L),
    stringsAsFactors = FALSE
  ),
  expand.grid(
    coding = "all_noncredit_missing",
    design = c("target_optimal", "uniform"),
    replicate = 1L,
    stringsAsFactors = FALSE
  )
)
subsample_configs$fit_id <- with(
  subsample_configs,
  paste(coding, design, sprintf("rep%02d", replicate), sep = "_")
)

read_csv_or_empty <- function(path) {
  if (file.exists(path)) read.csv(path, stringsAsFactors = FALSE) else data.frame()
}
append_csv <- function(rows, path) {
  old <- read_csv_or_empty(path)
  write.csv(rbind(old, rows), path, row.names = FALSE)
}
boundary_count <- function(fit, tolerance = 1e-5) {
  if (!isTRUE(fit$converged)) return(NA_integer_)
  sum(abs(fit$intercept + 6) <= tolerance |
        abs(fit$intercept - 6) <= tolerance) +
    sum(abs(fit$discrimination - 0.2) <= tolerance |
          abs(fit$discrimination - 3.0) <= tolerance)
}
get_Y <- function(coding) {
  if (coding == "primary") analysis$Y_primary else analysis$Y_missing_sensitivity
}
get_weights <- function(weighting) {
  if (weighting == "senate") analysis$SENWT else rep(1, analysis$analysis_n)
}

full_results_path <- file.path(output_dir, "full_results.csv")
subsample_results_path <- file.path(output_dir, "subsample_results.csv")
item_results_path <- file.path(output_dir, "item_results.csv")
full_results <- read_csv_or_empty(full_results_path)
subsample_results <- read_csv_or_empty(subsample_results_path)
new_tasks <- 0L

for (config_index in seq_len(nrow(full_configs))) {
  cfg <- full_configs[config_index, , drop = FALSE]
  if (nrow(full_results) && cfg$fit_id %in% full_results$fit_id) next
  if (new_tasks >= max_new_tasks) break
  Y <- get_Y(cfg$coding)
  weights <- get_weights(cfg$weighting)
  elapsed <- system.time(fit <- tryCatch(
    fit_2pl_mml(Y, case_weights = weights, quadrature = quadrature),
    error = function(e) list(
      converged = FALSE, convergence_code = NA_integer_,
      message = conditionMessage(e)
    )
  ))["elapsed"]
  saveRDS(fit, file.path(fit_dir, paste0(cfg$fit_id, ".rds")))
  row <- data.frame(
    fit_id = cfg$fit_id, coding = cfg$coding, weighting = cfg$weighting,
    n = nrow(Y), items = ncol(Y), quadrature_nodes = quadrature_nodes,
    converged = isTRUE(fit$converged),
    convergence_code = if (is.null(fit$convergence_code)) NA_integer_ else fit$convergence_code,
    boundary_count = boundary_count(fit),
    objective = if (isTRUE(fit$converged)) fit$objective else NA_real_,
    elapsed_seconds = as.numeric(elapsed),
    message = if (is.null(fit$message)) "" else fit$message,
    stringsAsFactors = FALSE
  )
  append_csv(row, full_results_path)
  if (isTRUE(fit$converged)) {
    item_rows <- data.frame(
      fit_id = cfg$fit_id, fit_type = "full", item = colnames(Y),
      difficulty = fit$difficulty,
      discrimination = fit$discrimination,
      log_discrimination = fit$log_discrimination,
      standard_error_difficulty = NA_real_,
      stringsAsFactors = FALSE
    )
    append_csv(item_rows, item_results_path)
  }
  new_tasks <- new_tasks + 1L
  full_results <- read_csv_or_empty(full_results_path)
  message("Completed PISA full task: ", cfg$fit_id)
}

if (new_tasks < max_new_tasks) {
  for (config_index in seq_len(nrow(subsample_configs))) {
    cfg <- subsample_configs[config_index, , drop = FALSE]
    if (nrow(subsample_results) && cfg$fit_id %in% subsample_results$fit_id) next
    if (new_tasks >= max_new_tasks) break
    benchmark_id <- if (cfg$coding == "primary") {
      "primary_weighted"
    } else {
      "missing_weighted"
    }
    benchmark_path <- file.path(fit_dir, paste0(benchmark_id, ".rds"))
    if (!file.exists(benchmark_path)) next
    benchmark <- readRDS(benchmark_path)
    if (!isTRUE(benchmark$converged)) next
    Y <- get_Y(cfg$coding)
    method <- if (cfg$design == "target_optimal") "target_optimal" else "uniform"
    compute_variance <- cfg$coding == "primary" &&
      cfg$design == "target_optimal" && cfg$replicate == 1L
    seed <- seed_base + 1000L * match(cfg$coding, c("primary", "all_noncredit_missing")) +
      100L * match(cfg$design, c("target_optimal", "uniform")) + cfg$replicate
    set.seed(seed)
    elapsed <- system.time(fit <- tryCatch(
      fit_2pl_mml_two_stage(
        Y, r0 = r0, r = r, method = method, target = "difficulty",
        floor_mixture = floor_mixture, quadrature = quadrature,
        compute_variance = compute_variance, strata = analysis$BOOKID,
        base_weights = analysis$SENWT, regularization = "lower_bound"
      ),
      error = function(e) list(
        converged = FALSE, convergence_code = NA_integer_,
        message = conditionMessage(e)
      )
    ))["elapsed"]
    saveRDS(fit, file.path(fit_dir, paste0(cfg$fit_id, ".rds")))
    difficulty_error <- if (isTRUE(fit$converged)) {
      fit$difficulty - benchmark$difficulty
    } else rep(NA_real_, ncol(Y))
    row <- data.frame(
      fit_id = cfg$fit_id, coding = cfg$coding, design = cfg$design,
      replicate = cfg$replicate, seed = seed,
      r0 = if (method == "target_optimal") r0 else 0L, r = r,
      floor_mixture = if (method == "target_optimal") floor_mixture else 0,
      quadrature_nodes = quadrature_nodes,
      compute_variance = compute_variance,
      converged = isTRUE(fit$converged),
      convergence_code = if (is.null(fit$convergence_code)) NA_integer_ else fit$convergence_code,
      boundary_count = boundary_count(fit),
      difficulty_mse_full = mean(difficulty_error^2),
      difficulty_mae_full = mean(abs(difficulty_error)),
      difficulty_correlation_full = if (isTRUE(fit$converged)) {
        cor(fit$difficulty, benchmark$difficulty)
      } else NA_real_,
      elapsed_seconds = as.numeric(elapsed),
      effective_probability_n = if (isTRUE(fit$converged)) fit$effective_probability_n else NA_real_,
      min_probability = if (isTRUE(fit$converged)) fit$min_probability else NA_real_,
      max_probability = if (isTRUE(fit$converged)) fit$max_probability else NA_real_,
      message = if (is.null(fit$message)) "" else fit$message,
      stringsAsFactors = FALSE
    )
    append_csv(row, subsample_results_path)
    if (isTRUE(fit$converged)) {
      se <- if (compute_variance) fit$standard_error_target else rep(NA_real_, ncol(Y))
      item_rows <- data.frame(
        fit_id = cfg$fit_id, fit_type = "subsample", item = colnames(Y),
        difficulty = fit$difficulty,
        discrimination = fit$discrimination,
        log_discrimination = fit$log_discrimination,
        standard_error_difficulty = se,
        stringsAsFactors = FALSE
      )
      append_csv(item_rows, item_results_path)
    }
    new_tasks <- new_tasks + 1L
    subsample_results <- read_csv_or_empty(subsample_results_path)
    message("Completed PISA subsample task: ", cfg$fit_id)
  }
}

message("New tasks completed: ", new_tasks)
message("PISA application checkpoint: ", output_dir)
