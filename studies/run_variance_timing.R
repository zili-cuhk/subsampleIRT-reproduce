# Cost and accuracy of variance estimation for the fixed-size procedure
# (Study C datasets).
#   Rscript studies/run_variance_timing.R <cell 1..9> <rep>
# Regenerates the data, hold-out split, preliminary fit, difficulty-optimal
# design and fixed r = 10,000 draw of run_studyC.R (same seeds; every random
# step resets the seed, so the full-data fits can be skipped), refits the
# fixed-size estimate and times
#   full  central-difference Hessian on all r draws plus the scores
#         (sandwich_ipw, as in Study A)
#   sub   central-difference Hessian on the first r_h draws, used as the bread
#         of the sandwich on all r draws (as with the stage-one Hessian of the
#         two-stage rule), for each r_h in R_HESSIAN (default 1000,2000,5000)
# and records, for every parameter family, the ratio of the standard errors
# from each sub-Hessian to those from the full Hessian. Full-data and fixed-r
# times for the same dataset are read from output/studyC by the summary script.
# Set TEST=1 for a smoke test (N = 10,000, r = 2,000) written to output_test/.

source("R/mirt_subsampling_core.R")
source("studies/config.R")
args <- as.integer(commandArgs(trailingOnly = TRUE))
cell <- args[1]; rep <- args[2]
test <- identical(Sys.getenv("TEST"), "1")
cells <- expand.grid(N = c(1e5, 5e5, 1e6), D = 1:3)
D <- cells$D[cell]; N <- if (test) 10000L else as.integer(cells$N[cell])
r0 <- 2000L
r_fixed <- if (test) 2000L else 10000L
r_h_set <- as.integer(strsplit(Sys.getenv("R_HESSIAN",
                                          if (test) "500,1000" else "1000,2000,5000"), ",")[[1]])
r_h_set <- r_h_set[r_h_set < r_fixed]
root <- if (test) "output_test" else "output"
out_dir <- file.path(root, "variance_timing2")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
file <- file.path(out_dir, sprintf("cell_%d_rep_%03d.rds", cell, rep))
if (file.exists(file)) quit(save = "no")

items <- study_items(D)
R <- study_correlation(D)
quad <- gh_normal_product(study_nodes(D), D)
spec <- mirt_spec(items$dim, items$free, D = D)
pen <- study_penalty(0.005)
fams <- c("difficulty", "discrimination", "guessing", if (D > 1L) "correlation")
tm <- function() proc.time()[["elapsed"]]
se_of <- function(fit, sw) {
  out <- lapply(fams, function(f) sqrt(pmax(diag(target_covariance(fit, sw, spec, f)), 0)))
  names(out) <- fams
  out
}

set.seed(study_seed("C", cell, rep, "data"))
sim <- simulate_mirt(N, items, R, study_booklets(D))
hold <- sample.int(N, round(0.05 * N))
resp_all <- prepare_responses(sim$Y)
resp <- subset_resp(resp_all, setdiff(seq_len(N), hold))
form <- sim$form[-hold]
rm(sim, resp_all); gc()
n <- resp$n; w <- rep(1, n)

set.seed(study_seed("C", cell, rep, "pilot"))
idx0 <- sample.int(n, r0, replace = TRUE)
pilot <- do.call(fit_mirt, c(list(subset_resp(resp, idx0), spec, quad, pen), fit_controls))
des <- design_from_pilot(pilot$eta, resp, spec, quad, pen, w, "difficulty", strata = form)
prob <- des$designs$difficulty$probability

set.seed(study_seed("C", cell, rep, "final"))
idx <- draw_indices(r_fixed, prob)
fit <- do.call(fit_ipw, c(list(resp, idx, prob, w, spec, quad, pen, pilot$eta), fit_controls))

# (full) Hessian on all r draws
t0 <- tm()
sw_full <- sandwich_ipw(fit, resp, spec, quad, pen)
t_full <- tm() - t0
se_full <- se_of(fit, sw_full)

# (sub) Hessian of the fixed-normalization criterion on the first r_h draws
# (normalizer r_h * W, as for the stage-one Hessian), then scores on all draws
sub_results <- lapply(r_h_set, function(r_h) {
  sel <- seq_len(r_h)
  sub_h <- subset_resp(resp, idx[sel])
  om_h <- fit$omega[sel]
  norm_h <- r_h * fit$W
  t0 <- tm()
  H <- numerical_hessian(function(e) evaluate_mirt(e, sub_h, om_h, norm_h, spec, quad,
                                                   pen)$gradient, fit$eta)
  t_h <- tm() - t0
  t0 <- tm()
  sw <- sandwich_ipw(fit, resp, spec, quad, pen, bread = H)
  t_s <- tm() - t0
  se <- se_of(fit, sw)
  ratio <- lapply(fams, function(f) se[[f]] / se_full[[f]])
  names(ratio) <- fams
  list(r_h = r_h, hessian_seconds = t_h, scores_seconds = t_s, se_ratio = ratio,
       min_eig = min(eigen(H, symmetric = TRUE, only.values = TRUE)$values))
})

saveRDS(list(cell = cells[cell, ], rep = rep, N = N, D = D, r = r_fixed, p = spec$p,
             fixed_fit_seconds = fit$elapsed, pilot_seconds = pilot$elapsed,
             score_seconds = des$score_seconds,
             probability_seconds = des$probability_seconds,
             variance_full_seconds = t_full, min_eig_full = sw_full$min_eig_bread,
             sub = sub_results, converged = fit$converged,
             contacts = fit$boundary_contacts), file)
cat(sprintf("variance timing cell %d rep %d: full %.1f s; sub-Hessians %s s\n", cell, rep,
            t_full, paste(sprintf("%d: %.1f", r_h_set,
                                  sapply(sub_results, `[[`, "hessian_seconds")), collapse = ", ")))
