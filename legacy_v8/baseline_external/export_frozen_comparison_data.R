#!/usr/bin/env Rscript

script_arg <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", script_arg, value = TRUE)
script_path <- if (length(file_arg)) sub("^--file=", "", file_arg[1]) else getwd()
root <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)
source(file.path(root, "R", "irt_2pl_mml_core.R"))
output_dir <- file.path(root, "baseline_external", "input")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

make_dataset <- function(cell) {
  if (cell == "J20_complete") {
    n <- 8000L; items <- 20L; seed <- 202618010L
  } else if (cell == "J40_four_forms") {
    n <- 15000L; items <- 40L; seed <- 202618040L
  } else stop("Unknown cell")
  set.seed(seed)
  difficulty <- seq(-1.6, 1.6, length.out = items)
  discrimination <- seq(0.65, 1.45, length.out = items)
  Y <- simulate_2pl(n, difficulty, discrimination)
  if (cell == "J40_four_forms") {
    form <- sample.int(4L, n, replace = TRUE)
    administered <- list(1:22, 9:30, 19:40, c(1:10, 29:40))
    keep <- matrix(FALSE, n, items)
    for (level in seq_along(administered)) {
      index <- which(form == level)
      if (length(index)) keep[index, administered[[level]]] <- TRUE
    }
    Y[!keep] <- NA
  }
  Y[is.na(Y)] <- -9
  list(
    Y = Y,
    truth = data.frame(
      item = seq_len(items), discrimination = discrimination,
      difficulty = difficulty, intercept = -discrimination * difficulty
    ),
    seed = seed
  )
}

for (cell in c("J20_complete", "J40_four_forms")) {
  bundle <- make_dataset(cell)
  write.table(
    bundle$Y, file.path(output_dir, paste0(cell, "_Y.csv")),
    row.names = FALSE, col.names = FALSE, sep = ",", quote = FALSE
  )
  write.csv(
    bundle$truth, file.path(output_dir, paste0(cell, "_truth.csv")),
    row.names = FALSE
  )
}
cat("FROZEN_COMPARISON_EXPORT_OK\n")
