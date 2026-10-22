#!/usr/bin/env Rscript

script_arg <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", script_arg, value = TRUE)
script_path <- if (length(file_arg)) sub("^--file=", "", file_arg[1]) else getwd()
root <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)
source(file.path(root, "R", "irt_2pl_mml_core.R"))

analysis <- readRDS(file.path(
  root, "real_data_audit", "output", "pisa2022_aus_math_analysis.rds"
))
Y <- analysis$Y_primary[, seq_len(8L), drop = FALSE]
keep <- rowSums(!is.na(Y)) > 0L
Y <- Y[keep, , drop = FALSE]
weights <- analysis$SENWT[keep]
strata <- analysis$BOOKID[keep]
quadrature <- normal_gauss_quadrature(7L)

full <- fit_2pl_mml(
  Y, case_weights = weights, quadrature = quadrature,
  maxit = 150L, reltol = 1e-7
)
stopifnot(
  full$converged, length(full$difficulty) == 8L,
  all(is.finite(full$difficulty)), all(is.finite(full$discrimination))
)

set.seed(202620261L)
subsample <- fit_2pl_mml_two_stage(
  Y, r0 = 700L, r = 1400L, method = "target_optimal",
  target = "difficulty", floor_mixture = 0.10,
  regularization = "lower_bound",
  quadrature = quadrature, compute_variance = FALSE,
  strata = strata, base_weights = weights
)
stopifnot(
  subsample$converged, length(subsample$difficulty) == 8L,
  all(is.finite(subsample$difficulty)),
  is.finite(subsample$effective_probability_n),
  subsample$pilot_used_for_estimation == FALSE
)
cat(
  "PISA_APPLICATION_SMOKE_OK\n",
  "debug_items=8\n",
  "debug_n=", nrow(Y), "\n",
  "full_objective=", full$objective, "\n",
  "subsample_difficulty_mse_full=",
  mean((subsample$difficulty - full$difficulty)^2), "\n",
  sep = ""
)
