# Study C: computation and amortized fitting along a penalty/model path.
#   Rscript studies/run_studyC.R <cell 1..9> <rep_first> <rep_last>
# Cells: D in {1,2,3} x N in {1e5, 5e5, 1e6}; booklet design; 20 replicates.
# Records wall time, optimizer evaluations and person-node-item units for
# full-data fits (cold and pilot-warm starts) and two-stage IPW fits.

source("R/mirt_subsampling_core.R")
source("studies/config.R")
args <- as.integer(commandArgs(trailingOnly = TRUE))
cell <- args[1]; reps <- args[2]:args[3]
cells <- expand.grid(N = c(1e5, 5e5, 1e6), D = 1:3)
D <- cells$D[cell]; N <- as.integer(cells$N[cell])
r0 <- 2000L; r_fixed <- 10000L; eps_b <- 0.02; r1 <- 1000L
items <- study_items(D)
R <- study_correlation(D)
quad <- gh_normal_product(study_nodes(D), D)
spec_mixed <- mirt_spec(items$dim, items$free, D = D)
spec_2pl <- mirt_spec(items$dim, rep(FALSE, nrow(items)), D = D)
spec_3pl <- mirt_spec(items$dim, rep(TRUE, nrow(items)), D = D)
path <- list(
  list(label = "mixed_0.005", spec = spec_mixed, penalty = study_penalty(0.005)),
  list(label = "mixed_0.002", spec = spec_mixed, penalty = study_penalty(0.002)),
  list(label = "mixed_0.010", spec = spec_mixed, penalty = study_penalty(0.010)),
  list(label = "mixed_0.020", spec = spec_mixed, penalty = study_penalty(0.020)),
  list(label = "2pl", spec = spec_2pl, penalty = study_penalty(0.005)),
  list(label = "3pl_all", spec = spec_3pl, penalty = study_penalty(0.005)))
pen <- path[[1]]$penalty
out_dir <- sprintf("output/studyC/cell_%d", cell)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
timed <- function(expr) { t0 <- proc.time()[["elapsed"]]; v <- expr
  attr(v, "wall") <- proc.time()[["elapsed"]] - t0; v }

for (rep in reps) {
  file <- file.path(out_dir, sprintf("rep_%03d.rds", rep))
  if (file.exists(file)) next
  set.seed(study_seed("C", cell, rep, "data"))
  sim <- simulate_mirt(N, items, R, study_booklets(D))
  hold <- sample.int(N, round(0.05 * N))
  resp_all <- prepare_responses(sim$Y)
  resp <- subset_resp(resp_all, setdiff(seq_len(N), hold))
  resp_hold <- subset_resp(resp_all, hold)
  form <- sim$form[-hold]
  rm(sim, resp_all); gc()
  n <- resp$n; w <- rep(1, n)

  # Pilot (shared by warm full fits and all IPW fits)
  set.seed(study_seed("C", cell, rep, "pilot"))
  idx0 <- sample.int(n, r0, replace = TRUE)
  sub0 <- subset_resp(resp, idx0)
  pilot <- do.call(fit_mirt, c(list(sub0, spec_mixed, quad, pen), fit_controls))

  # Full-data fits at the design point
  full_cold <- do.call(fit_mirt, c(list(resp, spec_mixed, quad, pen), fit_controls))
  full_warm <- do.call(fit_mirt, c(list(resp, spec_mixed, quad, pen,
                                        start = pilot$eta), fit_controls))

  # Score pass and design
  cnt <- new_counter()
  des <- design_from_pilot(pilot$eta, resp, spec_mixed, quad, pen, w,
                           "difficulty", strata = form, counter = cnt)
  prob <- des$designs$difficulty$probability

  set.seed(study_seed("C", cell, rep, "final"))
  idx <- draw_indices(r_fixed, prob)
  ipw_fixed <- do.call(fit_ipw, c(list(resp, idx, prob, w, spec_mixed, quad, pen,
                                       pilot$eta), fit_controls))
  set.seed(study_seed("C", cell, rep, "final"))
  idx_u <- draw_indices(r_fixed, des$stratified_uniform)
  unif_fixed <- do.call(fit_ipw, c(list(resp, idx_u, des$stratified_uniform, w,
                                        spec_mixed, quad, pen, pilot$eta), fit_controls))
  set.seed(study_seed("C", cell, rep, "stage2"))
  ts <- timed(do.call(two_stage_fit, c(list(resp, prob, w, spec_mixed, quad, pen,
                                            target = "difficulty", epsilon = eps_b,
                                            r1 = r1, start = pilot$eta), fit_controls)))

  # Amortized path: full data (warm-started in sequence) vs one IPW draw
  full_path <- fit_path(resp, NULL, NULL, w, quad, path, full_warm$eta, spec_mixed,
                        factr = fit_controls$factr, pgtol = fit_controls$pgtol,
                        maxit = fit_controls$maxit)
  sub_path <- fit_path(resp, idx, prob, w, quad, path, ipw_fixed$eta, spec_mixed,
                       factr = fit_controls$factr, pgtol = fit_controls$pgtol,
                       maxit = fit_controls$maxit)
  path_rows <- do.call(rbind, lapply(seq_along(path), function(l) {
    sp <- path[[l]]$spec
    data.frame(rep = rep, label = path[[l]]$label,
               full_seconds = full_path[[l]]$elapsed, full_evals = full_path[[l]]$evaluations,
               sub_seconds = sub_path[[l]]$elapsed, sub_evals = sub_path[[l]]$evaluations,
               difficulty_mse = mean((target_value(sub_path[[l]]$eta, sp, "difficulty") -
                                        target_value(full_path[[l]]$eta, sp, "difficulty"))^2),
               heldout_full = heldout_nll(full_path[[l]]$eta, resp_hold, sp, quad),
               heldout_sub = heldout_nll(sub_path[[l]]$eta, resp_hold, sp, quad),
               full_contacts = full_path[[l]]$boundary_contacts,
               sub_contacts = sub_path[[l]]$boundary_contacts)
  }))

  # Efficiency of the design-point probabilities along the mixed-model path
  # (exact Phi ratios from full-data scores; only for N = 1e5 to limit cost).
  eff <- NULL
  if (N <= 1e5) {
    eff <- do.call(rbind, lapply(1:4, function(l) {
      dl <- design_from_pilot(full_path[[l]]$eta, resp, spec_mixed, quad,
                              path[[l]]$penalty, w, "difficulty", strata = form)
      h <- dl$designs$difficulty$h
      data.frame(rep = rep, label = path[[l]]$label,
                 efficiency_ratio = sum(h^2 / prob) / sum(h^2 / dl$designs$difficulty$probability))
    }))
  }

  units_per_pass <- sum(resp$M) * length(quad$weight)
  summ <- data.frame(
    rep = rep, D = D, N = N, nodes = length(quad$weight), units_per_pass = units_per_pass,
    full_cold_seconds = full_cold$elapsed, full_cold_evals = full_cold$evaluations,
    full_warm_seconds = full_warm$elapsed, full_warm_evals = full_warm$evaluations,
    pilot_seconds = pilot$elapsed, score_seconds = des$score_seconds,
    probability_seconds = des$probability_seconds,
    ipw_fixed_seconds = ipw_fixed$elapsed, ipw_fixed_evals = ipw_fixed$evaluations,
    unif_fixed_seconds = unif_fixed$elapsed,
    two_stage_seconds = attr(ts, "wall"), r_hat = ts$r_hat,
    mse_b_ipw_fixed = mean((target_value(ipw_fixed$eta, spec_mixed, "difficulty") -
                              target_value(full_warm$eta, spec_mixed, "difficulty"))^2),
    mse_b_unif_fixed = mean((target_value(unif_fixed$eta, spec_mixed, "difficulty") -
                               target_value(full_warm$eta, spec_mixed, "difficulty"))^2),
    mse_b_two_stage = mean((target_value(ts$final$eta, spec_mixed, "difficulty") -
                              target_value(full_warm$eta, spec_mixed, "difficulty"))^2),
    full_cold_vs_warm_maxdiff = max(abs(full_cold$eta - full_warm$eta)),
    full_projected_gradient = full_warm$projected_gradient_inf)
  saveRDS(list(cell = cells[cell, ], summary = summ, path = path_rows,
               efficiency = eff, host = Sys.info()[["nodename"]],
               blas = extSoftVersion()[["BLAS"]]), file)
  cat(sprintf("cell %d rep %d done\n", cell, rep))
}
