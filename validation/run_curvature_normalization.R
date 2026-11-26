# (a) OPG versus Hessian working curvature for the design, and (b) fixed
# versus self-normalized inverse-probability weighting, in penalized
# two-dimensional settings.
#   Rscript validation/run_curvature_normalization.R <setting> <dataset>
# Settings (N = 50,000, D = 2, booklet design as Study A cell 4):
#   eq   equal base weights, guessing-penalty strength 0.005
#   wt   log-normal base weights (sd 0.7), strength 0.005
#   pen  equal weights, strength 0.020 (larger penalty gradient)
# For the difficulty and joint targets: criterion ratios under oracle
# influence norms (full-data Hessian at the full-data estimate), realized MSE
# over V_DRAWS (default 50) common-seed draws with r = 5,000, and design cost.

source("R/mirt_subsampling_core.R")
source("studies/config.R")
args <- commandArgs(trailingOnly = TRUE)
setting <- args[1]; ds <- as.integer(args[2])
n_draws <- as.integer(Sys.getenv("V_DRAWS", "50"))
out_dir <- "output/validation/curvature"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
file <- file.path(out_dir, sprintf("%s_ds_%03d.rds", setting, ds))
if (file.exists(file)) quit(save = "no")
D <- 2L; N <- 50000L; r0 <- 2000L; r <- 5000L
items <- study_items(D); R <- study_correlation(D)
spec <- mirt_spec(items$dim, items$free, D = D)
quad <- gh_normal_product(11L, D)
pen <- study_penalty(if (setting == "pen") 0.020 else 0.005)
tm <- function() proc.time()[["elapsed"]]

set.seed(study_seed("A", 4L, ds, "data"))
sim <- simulate_mirt(N, items, R, study_booklets(D))
resp <- prepare_responses(sim$Y); form <- sim$form
set.seed(study_seed("A", 4L, ds, "data") + 7L)
w <- if (setting == "wt") exp(rnorm(N, 0, 0.7)) else rep(1, N)
w <- w / mean(w)
W <- sum(w)
gr_full <- function(e) evaluate_mirt(e, resp, w, W, spec, quad, pen)$gradient

full <- do.call(fit_mirt_multistart, c(list(resp, spec, quad, pen, omega = w,
                starts = deterministic_starts(resp, w, spec, pen)), fit_controls))
set.seed(study_seed("A", 4L, ds, "pilot"))
idx0 <- sample.int(N, r0, replace = TRUE)
pilot <- do.call(fit_mirt, c(list(subset_resp(resp, idx0), spec, quad, pen, omega = w[idx0]),
                 fit_controls))
targets <- c("difficulty", "joint")
lb <- 0.10 / N

# designs from the pilot: OPG and Hessian working curvature
t0 <- tm(); des_opg <- design_from_pilot(pilot$eta, resp, spec, quad, pen, w, targets, strata = form)
t_opg <- tm() - t0
t0 <- tm(); H0 <- numerical_hessian(gr_full, pilot$eta, type = "central")
des_hes <- design_from_pilot(pilot$eta, resp, spec, quad, pen, w, targets, strata = form, curvature = H0)
t_hes <- tm() - t0
# oracle: full-data Hessian at the full-data estimate
H <- numerical_hessian(gr_full, full$eta, type = "central")
U <- person_scores(full$eta, resp, spec, quad)
gP <- penalty_value(full$eta, spec, pen)$gradient
Ainv <- solve(H)

phi_fixed <- function(V, prob) (sum(w^2 * rowSums(V^2) / prob) - sum(colSums(w * V)^2)) / W^2
phi_sn <- function(Vc, prob) sum(w^2 * rowSums(Vc^2) / prob) / W^2

# self-normalized design from the pilot (OPG curvature, penalty-centered scores)
U0 <- person_scores(pilot$eta, resp, spec, quad)
gP0 <- penalty_value(pilot$eta, spec, pen)$gradient
A0inv <- solve(des_opg$curvature)

summ <- list(); draws <- list()
for (tg in targets) {
  G <- target_jacobian(full$eta, spec, tg)
  V <- U %*% t(G %*% Ainv)                                # oracle influence vectors
  Vc <- sweep(U, 2L, gP, "-") %*% t(G %*% Ainv)
  p_or <- stratified_probabilities(w * sqrt(rowSums(V^2)), form, w, lb)
  p_or_sn <- stratified_probabilities(w * sqrt(rowSums(Vc^2)), form, w, lb)
  G0 <- target_jacobian(pilot$eta, spec, tg)
  p_sn <- stratified_probabilities(w * sqrt(rowSums((sweep(U0, 2L, gP0, "-") %*% t(G0 %*% A0inv))^2)),
                                   form, w, lb)
  probs <- list(stratified = des_opg$stratified_uniform, opg = des_opg$designs[[tg]]$probability,
                hessian = des_hes$designs[[tg]]$probability, oracle = p_or, sn_design = p_sn)
  crit <- sapply(probs, function(p) c(fixed = phi_fixed(V, p), sn = phi_sn(Vc, p)))
  summ[[tg]] <- data.frame(target = tg, design = colnames(crit),
                           fixed_ratio = crit["fixed", ] / phi_fixed(V, p_or),
                           sn_ratio = crit["sn", ] / phi_sn(Vc, p_or_sn),
                           cor_with_oracle = sapply(probs, function(p) cor(p, p_or)))
  for (d in seq_len(n_draws)) {
    for (m in c("stratified", "opg", "hessian", "sn_design")) {
      set.seed(study_seed("A", 4L, ds, "final") + d)
      idx <- draw_indices(r, probs[[m]])
      fx <- if (m != "sn_design") do.call(fit_ipw, c(list(resp, idx, probs[[m]], w, spec, quad, pen,
                                                            pilot$eta), fit_controls)) else NULL
      om <- w[idx] / probs[[m]][idx]
      fs <- if (m %in% c("opg", "sn_design")) do.call(fit_mirt, c(list(subset_resp(resp, idx), spec, quad, pen,
                                                          omega = om, normalizer = sum(om), start = pilot$eta),
                                                     fit_controls)) else NULL
      err <- function(f) if (is.null(f)) NA_real_ else
        mean((target_value(f$eta, spec, tg) - target_value(full$eta, spec, tg))^2)
      draws[[length(draws) + 1L]] <- data.frame(target = tg, draw = d, design = m,
        mse_fixed = err(fx), mse_sn = err(fs),
        conv_fixed = if (is.null(fx)) NA else fx$converged, conv_sn = if (is.null(fs)) NA else fs$converged,
        contacts = (if (is.null(fx)) 0 else fx$boundary_contacts) + (if (is.null(fs)) 0 else fs$boundary_contacts))
    }
  }
}
saveRDS(list(setting = setting, dataset = ds, criteria = do.call(rbind, summ),
             draws = do.call(rbind, draws), seconds = c(opg_design = t_opg, hessian_design = t_hes),
             min_eig = c(H0 = min(eigen(H0, TRUE, TRUE)$values), H = min(eigen(H, TRUE, TRUE)$values),
                         OPG0 = min(eigen(des_opg$curvature, TRUE, TRUE)$values)),
             grad_penalty_norm = sqrt(sum(gP^2)), full_converged = full$converged,
             pilot_converged = pilot$converged), file)
cat(sprintf("%s dataset %d done\n", setting, ds))
