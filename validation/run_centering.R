# Size of the centering term in the conditional covariance (Section 4.1 of the
# main article): B = W^-2 {sum_i w_i^2 u_i u_i' / pi_i - U U'}, U = sum_i w_i u_i.
#   Rscript validation/run_centering.R sim <cell 1..6> <dataset> [multiplier]
#   Rscript validation/run_centering.R timss <grade>
# sim: data of Study A (N = 50,000; cells as in studies/run_studyA.R). With
#   multiplier 1 the full-data estimate is read from
#   output/studyA/cell_<cell>/rep_<dataset>.rds; otherwise both penalty
#   strengths (guessing 0.005, log-discrimination 0.001) are multiplied by
#   <multiplier> and the full data are refitted from that estimate.
# timss: sum-zero calibration of run_timss.R; full-data estimate from
#   output/timss/G<grade>_sumzero/full_warm.rds. The forward-difference Hessian
#   (about one hour at grade 4) is saved first, so a rerun resumes after it.
# For every target, with oracle influence vectors v_i = G A^{-1} u_i at the
# full-data estimate (A: Hessian of the full-data criterion, central [sim] or
# forward [timss] differences of the analytic gradient), the script records for
# each baseline design and for the target's constrained optimal design
#   Phi = sum_i w_i^2 ||v_i||^2 / pi_i   and   C = ||sum_i w_i v_i||^2,
# so that the centered covariance trace is (Phi - C) / (r W^2), together with
# the largest coordinatewise ratio of uncentered to centered standard errors.

source("R/mirt_subsampling_core.R")
source("studies/config.R")
args <- commandArgs(trailingOnly = TRUE)
mode <- args[1]
out_dir <- "output/validation/centering"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
tm <- function() proc.time()[["elapsed"]]

centering_rows <- function(eta, U, w, spec, A, targets, baselines, strata, lb, label) {
  Ainv <- solve(A)
  rows <- list()
  for (tg in targets) {
    G <- target_jacobian(eta, spec, tg)
    if (!nrow(G)) next
    V <- U %*% t(G %*% Ainv)                              # n x K, v_i = G A^{-1} u_i
    h <- w * sqrt(rowSums(V^2))
    probs <- c(baselines, list(optimal = stratified_probabilities(h, strata, w, lb)))
    c_k <- colSums(w * V)^2                               # coordinatewise centering term
    for (d in names(probs)) {
      phi_k <- colSums(w^2 * V^2 / probs[[d]])            # coordinatewise uncentered criterion
      ratio_k <- sqrt(phi_k / (phi_k - c_k))              # uncentered / centered standard error
      rows[[length(rows) + 1L]] <- cbind(label, data.frame(
        target = tg, design = d, K = ncol(V), Phi = sum(phi_k), C = sum(c_k),
        share = sum(c_k) / sum(phi_k), coord_share_max = max(c_k / phi_k),
        se_ratio_max = max(ratio_k), se_ratio_median = median(ratio_k)))
    }
    rm(V)
  }
  do.call(rbind, rows)
}

if (mode == "sim") {
  cell <- as.integer(args[2]); ds <- as.integer(args[3])
  mult <- if (length(args) >= 4) as.numeric(args[4]) else 1
  file <- file.path(out_dir, sprintf("res_sim_cell%d_ds%03d_m%g.rds", cell, ds, mult))
  if (file.exists(file)) quit(save = "no")
  cells <- data.frame(D = rep(1:3, each = 2), design = rep(c("complete", "booklet"), 3))
  D <- cells$D[cell]; booklet <- cells$design[cell] == "booklet"
  N <- 50000L
  items <- study_items(D); R <- study_correlation(D)
  spec <- mirt_spec(items$dim, items$free, D = D)
  quad <- gh_normal_product(study_nodes(D), D)
  pen <- mirt_penalty(guessing_strength = 0.005 * mult,
                      log_discrimination_strength = 0.001 * mult)
  set.seed(study_seed("A", cell, ds, "data"))
  sim <- simulate_mirt(N, items, R, if (booklet) study_booklets(D) else NULL)
  resp <- prepare_responses(sim$Y)
  w <- rep(1, N); W <- sum(w)
  ref <- readRDS(sprintf("output/studyA/cell_%d/rep_%03d.rds", cell, ds))$full
  t0 <- tm()
  if (mult == 1) {
    eta <- ref$eta
    fit_info <- c(converged = ref$converged, contacts = ref$contacts,
                  projected_gradient = ref$projected_gradient)
  } else {
    f <- do.call(fit_mirt, c(list(resp, spec, quad, pen, omega = w, start = ref$eta),
                             fit_controls))
    eta <- f$eta
    fit_info <- c(converged = f$converged, contacts = f$boundary_contacts,
                  projected_gradient = f$projected_gradient_inf)
  }
  gr_full <- function(e) evaluate_mirt(e, resp, w, W, spec, quad, pen)$gradient
  A <- numerical_hessian(gr_full, eta, type = "central")
  U <- person_scores(eta, resp, spec, quad)
  gP <- penalty_value(eta, spec, pen)$gradient
  targets <- c("difficulty", "discrimination", "guessing", if (D > 1L) "correlation", "joint")
  label <- data.frame(setting = "sim", cell = cell, D = D, data_design = cells$design[cell],
                      dataset = ds, multiplier = mult)
  rows <- centering_rows(eta, U, w, spec, A, targets, list(uniform = rep(1 / N, N)),
                         if (booklet) sim$form else NULL, 0.10 / N, label)
  saveRDS(list(rows = rows, grad_penalty_norm = sqrt(sum(gP^2)),
               score_identity = max(abs(colSums(w * U) / W - gP)),
               min_eig = min(eigen(A, symmetric = TRUE, only.values = TRUE)$values),
               fit = fit_info, eta = eta, seconds = tm() - t0), file)
  cat(sprintf("centering: cell %d dataset %d multiplier %g done (%.0f s)\n", cell, ds, mult, tm() - t0))
}

if (mode == "timss") {
  grade <- as.integer(args[2]); gtag <- paste0("G", grade)
  file <- file.path(out_dir, sprintf("res_timss_%s.rds", gtag))
  if (file.exists(file)) quit(save = "no")
  dat <- readRDS(sprintf("output/timss/timss2023_%s_2domain.rds", gtag))
  resp <- prepare_responses(dat$Y, group = dat$group, block = dat$block)
  w <- dat$weight; W <- sum(w)
  N <- resp$n; G <- length(dat$country)
  spec <- mirt_spec(dat$dimension, dat$free_guessing, D = 2L, G = G,
                    mean_constraint = "sum_zero",
                    group_mass = tapply(w, factor(dat$group, levels = seq_len(G)), sum))
  quad <- gh_normal_product(11L, 2L)
  pen <- study_penalty()
  chunk <- 5000L
  eta <- readRDS(sprintf("output/timss/%s_sumzero/full_warm.rds", gtag))$eta
  t0 <- tm()
  hfile <- file.path(out_dir, sprintf("hessian_timss_%s.rds", gtag))
  A <- if (file.exists(hfile)) readRDS(hfile) else {
    H <- numerical_hessian(function(e) evaluate_mirt(e, resp, w, W, spec, quad, pen,
                                                     chunk)$gradient, eta, type = "forward")
    saveRDS(H, hfile)
    H
  }
  t_hessian <- tm() - t0
  U <- person_scores(eta, resp, spec, quad, chunk)
  gP <- penalty_value(eta, spec, pen)$gradient
  s <- as.factor(dat$group)
  mass <- tapply(w, s, sum) / W
  pi_su <- as.numeric(mass[as.character(s)] / table(s)[as.character(s)])
  label <- data.frame(setting = "timss", cell = 0L, D = 2L, data_design = gtag,
                      dataset = 0L, multiplier = 1)
  rows <- centering_rows(eta, U, w, spec, A,
                         c("difficulty", "discrimination", "guessing", "correlation", "mean", "joint"),
                         list(uniform = rep(1 / N, N), stratified_uniform = pi_su),
                         dat$group, 0.10 / N, label)
  saveRDS(list(rows = rows, grad_penalty_norm = sqrt(sum(gP^2)),
               score_identity = max(abs(colSums(w * U) / W - gP)),
               min_eig = min(eigen(A, symmetric = TRUE, only.values = TRUE)$values),
               hessian_seconds = t_hessian, seconds = tm() - t0), file)
  cat(sprintf("centering: TIMSS %s done (%.0f s, Hessian %.0f s)\n", gtag, tm() - t0, t_hessian))
}
