#!/usr/bin/env Rscript

script_arg <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", script_arg, value = TRUE)
script_path <- if (length(file_arg)) sub("^--file=", "", file_arg[1]) else getwd()
root <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)
audit_dir <- file.path(root, "real_data_audit")
output_dir <- file.path(audit_dir, "output", "application_all_items")

expected_files <- c(
  file.path(audit_dir, "STU_COG_SPSS.zip"),
  file.path(audit_dir, "STU_QQQ_SPSS.zip"),
  file.path(audit_dir, "output", "pisa2022_aus_math_analysis.rds"),
  file.path(output_dir, "full_results.csv"),
  file.path(output_dir, "subsample_results.csv"),
  file.path(output_dir, "item_results.csv"),
  file.path(output_dir, "design_summary.csv"),
  file.path(output_dir, "paired_design_summary.csv"),
  file.path(output_dir, "full_comparison_summary.csv"),
  file.path(output_dir, "inference_summary.csv")
)
stopifnot(all(file.exists(expected_files)))

hash <- tools::md5sum(expected_files[1:2])
stopifnot(all(!is.na(hash)))
stopifnot(
  file.info(expected_files[1])$size == 480779795,
  file.info(expected_files[2])$size == 682364259
)

analysis <- readRDS(expected_files[3])
stopifnot(
  analysis$full_australia_n == 13437L,
  analysis$binary_eligible_n == 12527L,
  analysis$analysis_n == 12527L,
  nrow(analysis$Y_primary) == 12527L,
  ncol(analysis$Y_primary) == 152L,
  identical(dim(analysis$Y_primary), dim(analysis$Y_missing_sensitivity)),
  all(analysis$Y_primary[!is.na(analysis$Y_primary)] %in% c(0, 1)),
  all(analysis$Y_missing_sensitivity[!is.na(analysis$Y_missing_sensitivity)] %in% c(0, 1)),
  all(rowSums(!is.na(analysis$Y_primary)) > 0),
  all(is.finite(analysis$SENWT)), all(analysis$SENWT > 0),
  !anyNA(analysis$BOOKID), length(unique(analysis$BOOKID)) == 34L,
  isTRUE(analysis$item_graph_connected),
  analysis$weight_ratio_cv < 1e-4
)

full <- read.csv(expected_files[4], stringsAsFactors = FALSE)
subsample <- read.csv(expected_files[5], stringsAsFactors = FALSE)
items <- read.csv(expected_files[6], stringsAsFactors = FALSE)
design <- read.csv(expected_files[7], stringsAsFactors = FALSE)
paired <- read.csv(expected_files[8], stringsAsFactors = FALSE)
inference <- read.csv(expected_files[10], stringsAsFactors = FALSE)
fit_files <- list.files(file.path(output_dir, "fits"), pattern = "[.]rds$", full.names = TRUE)

stopifnot(
  nrow(full) == 3L, nrow(subsample) == 12L, nrow(items) == 15L * 152L,
  length(fit_files) == 15L,
  !anyDuplicated(full$fit_id), !anyDuplicated(subsample$fit_id),
  !anyDuplicated(items[c("fit_id", "item")]),
  all(full$converged), all(subsample$converged),
  all(is.finite(full$objective)),
  all(is.finite(subsample$difficulty_mse_full)),
  all(is.finite(subsample$difficulty_mae_full)),
  all(is.finite(subsample$difficulty_correlation_full)),
  full$boundary_count[full$fit_id == "primary_weighted"] == 0L,
  max(subsample$boundary_count) <= ceiling(0.02 * 2L * 152L),
  setequal(design$design, c("target_optimal", "uniform")),
  paired$target_relative_reduction[paired$metric == "difficulty_mse_full"] > 0,
  paired$target_relative_reduction[paired$metric == "difficulty_mae_full"] > 0,
  paired$target_wins[paired$metric == "difficulty_mse_full"] >= 4L,
  inference$finite_positive_se == 152L,
  inference$full_benchmark_coverage_95 >= 0.90,
  inference$full_benchmark_coverage_95 <= 1
)

cat("PISA2022_APPLICATION_AUDIT_OK\n")
