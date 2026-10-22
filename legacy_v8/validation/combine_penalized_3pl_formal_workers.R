# Combine only complete, structurally valid formal worker outputs.

script_arg <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", script_arg, value = TRUE)
script_path <- if (length(file_arg)) sub("^--file=", "", file_arg[1]) else getwd()
root <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)
output_dir <- file.path(
  root, "validation", "output", "penalized_3pl_formal_200_v2"
)
cells <- c("identified_complete", "identified_incomplete", "weak_stress")
full_list <- list()
fit_list <- list()
inference_list <- list()
for (cell in cells) {
  worker <- file.path(output_dir, paste0("worker_", cell))
  full <- read.csv(file.path(worker, "full_results.csv"), stringsAsFactors = FALSE)
  fits <- read.csv(file.path(worker, "fit_results.csv"), stringsAsFactors = FALSE)
  if (nrow(full) != 200L || nrow(fits) != 1000L ||
      !all(full$cell == cell) || !all(fits$cell == cell) ||
      anyDuplicated(full[c("cell", "dataset_rep")]) ||
      anyDuplicated(fits[c("cell", "dataset_rep", "method")]) ||
      !all(full$converged) || !all(fits$converged)) {
    stop("Incomplete or invalid formal worker: ", cell)
  }
  full_list[[cell]] <- full
  fit_list[[cell]] <- fits
  inference_path <- file.path(worker, "inference_results.csv")
  if (cell != "weak_stress") {
    inference <- read.csv(inference_path, stringsAsFactors = FALSE)
    if (nrow(inference) != 200L * 2L * 36L ||
        anyDuplicated(inference[c(
          "cell", "dataset_rep", "method", "family", "item_number"
        )])) {
      stop("Incomplete formal inference worker: ", cell)
    }
    inference_list[[cell]] <- inference
  }
}
full <- do.call(rbind, full_list)
fits <- do.call(rbind, fit_list)
inference <- do.call(rbind, inference_list)
rownames(full) <- rownames(fits) <- rownames(inference) <- NULL
write.csv(full, file.path(output_dir, "full_results.csv"), row.names = FALSE)
write.csv(fits, file.path(output_dir, "fit_results.csv"), row.names = FALSE)
write.csv(inference, file.path(output_dir, "inference_results.csv"),
          row.names = FALSE)
cat("PENALIZED_3PL_FORMAL_WORKERS_COMBINED_OK\n")
