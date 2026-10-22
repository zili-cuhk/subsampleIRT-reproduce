#!/usr/bin/env Rscript

# Regenerate the first 30 independent datasets from the completed formal 2PL
# Monte Carlo campaign. The generator, seeds, item parameters, and incomplete-
# form design are intentionally identical to validation/run_2pl_repeated_data_mc.R.

script_arg <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", script_arg, value = TRUE)
script_path <- if (length(file_arg)) sub("^--file=", "", file_arg[1]) else getwd()
benchmark_dir <- normalizePath(dirname(script_path), mustWork = TRUE)
project_root <- normalizePath(file.path(benchmark_dir, "..", ".."), mustWork = TRUE)
source(file.path(project_root, "R", "irt_2pl_mml_core.R"))

input_dir <- file.path(benchmark_dir, "input")
dir.create(input_dir, recursive = TRUE, showWarnings = FALSE)

repetitions <- as.integer(Sys.getenv("CSDA_BENCHMARK_REPS", "30"))
if (!is.finite(repetitions) || repetitions < 1L || repetitions > 200L) {
  stop("CSDA_BENCHMARK_REPS must be an integer between 1 and 200.", call. = FALSE)
}

grid <- data.frame(
  cell = c("J20_complete", "J40_four_forms"),
  n = c(8000L, 15000L),
  items = c(20L, 40L),
  design = c("complete", "four_forms"),
  seed_base = c(202617010L, 202617040L),
  stringsAsFactors = FALSE
)

apply_four_forms <- function(Y, form) {
  administered <- list(1:22, 9:30, 19:40, c(1:10, 29:40))
  keep <- matrix(FALSE, nrow(Y), ncol(Y))
  for (level in seq_along(administered)) {
    index <- which(form == level)
    if (length(index)) keep[index, administered[[level]]] <- TRUE
  }
  Y[!keep] <- NA
  Y
}

manifest <- vector("list", nrow(grid) * repetitions)
position <- 0L
for (cell_index in seq_len(nrow(grid))) {
  cfg <- as.list(grid[cell_index, ])
  difficulty <- seq(-1.6, 1.6, length.out = cfg$items)
  discrimination <- seq(0.65, 1.45, length.out = cfg$items)
  truth <- data.frame(
    item = seq_len(cfg$items),
    discrimination = discrimination,
    difficulty = difficulty,
    intercept = -discrimination * difficulty
  )

  for (dataset_rep in seq_len(repetitions)) {
    data_seed <- cfg$seed_base + 1000L * dataset_rep
    set.seed(data_seed)
    Y <- simulate_2pl(cfg$n, difficulty, discrimination)
    if (cfg$design == "four_forms") {
      form <- sample.int(4L, cfg$n, replace = TRUE)
      Y <- apply_four_forms(Y, form)
    }
    Y[is.na(Y)] <- -9

    stem <- sprintf("%s_dataset_%03d", cfg$cell, dataset_rep)
    response_name <- paste0(stem, "_Y.csv")
    truth_name <- paste0(stem, "_truth.csv")
    write.table(
      Y, file.path(input_dir, response_name), row.names = FALSE,
      col.names = FALSE, sep = ",", quote = FALSE
    )
    write.csv(truth, file.path(input_dir, truth_name), row.names = FALSE)

    position <- position + 1L
    manifest[[position]] <- data.frame(
      cell = cfg$cell,
      dataset_rep = dataset_rep,
      data_seed = data_seed,
      n = cfg$n,
      items = cfg$items,
      design = cfg$design,
      response_file = response_name,
      truth_file = truth_name,
      stringsAsFactors = FALSE
    )
  }
}

manifest <- do.call(rbind, manifest)
write.csv(manifest, file.path(input_dir, "manifest.csv"), row.names = FALSE)
cat(sprintf("CSDA_REPEATED_INPUT_EXPORT_OK datasets=%d\n", nrow(manifest)))
