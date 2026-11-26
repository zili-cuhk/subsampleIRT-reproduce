# Validation of the implemented two-stage rule with the reused stage-one
# Hessian (the variant timed in Study C): coverage, standard-error
# calibration, selected sizes and failures, conditional on the data.
#   Rscript validation/run_twostage_inference.R <cell 1..9> <dataset> [r1]
# Data, hold-out split, pilot and design are those of Study C (same seeds).
# For each of V_DRAWS (default 40) independent nested draw streams, the rule
# is applied with the average and the worst-coordinate criterion at
# epsilon = 0.04, and errors are measured against the full-data estimate.

source("R/mirt_subsampling_core.R")
source("studies/config.R")
args <- commandArgs(trailingOnly = TRUE)
cell <- as.integer(args[1]); ds <- as.integer(args[2])
r1 <- if (length(args) > 2) as.integer(args[3]) else 1000L
n_draws <- as.integer(Sys.getenv("V_DRAWS", "40"))
eps <- 0.04
cells <- expand.grid(N = c(1e5, 5e5, 1e6), D = 1:3)
D <- cells$D[cell]; N <- as.integer(cells$N[cell])
r0 <- 2000L
items <- study_items(D); R <- study_correlation(D)
quad <- gh_normal_product(study_nodes(D), D)
spec <- mirt_spec(items$dim, items$free, D = D)
pen <- study_penalty(0.005)
out_dir <- "output/validation/twostage"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
file <- file.path(out_dir, sprintf("cell_%d_ds_%03d_r1_%d.rds", cell, ds, r1))
if (file.exists(file)) quit(save = "no")

set.seed(study_seed("C", cell, ds, "data"))
sim <- simulate_mirt(N, items, R, study_booklets(D))
hold <- sample.int(N, round(0.05 * N))
resp_all <- prepare_responses(sim$Y)
resp <- subset_resp(resp_all, setdiff(seq_len(N), hold))
form <- sim$form[-hold]
rm(sim, resp_all); gc()
n <- resp$n; w <- rep(1, n)

set.seed(study_seed("C", cell, ds, "pilot"))
idx0 <- sample.int(n, r0, replace = TRUE)
pilot <- do.call(fit_mirt, c(list(subset_resp(resp, idx0), spec, quad, pen), fit_controls))
full <- do.call(fit_mirt, c(list(resp, spec, quad, pen, start = pilot$eta), fit_controls))
des <- design_from_pilot(pilot$eta, resp, spec, quad, pen, w, "difficulty", strata = form)
prob <- des$designs$difficulty$probability
b_full <- target_value(full$eta, spec, "difficulty")
z <- qnorm(0.975)

rows <- list(); items_out <- list()
for (d in seq_len(n_draws)) {
  for (crit in c("mean", "max")) {
    set.seed(study_seed("C", cell, ds, "stage2") + 1000L * d)   # same stream for both criteria
    t0 <- proc.time()[["elapsed"]]
    ts <- tryCatch(do.call(two_stage_fit, c(list(resp, prob, w, spec, quad, pen,
                                                 target = "difficulty", epsilon = eps,
                                                 r1 = r1, start = pilot$eta, criterion = crit,
                                                 final_bread = "stage1"), fit_controls)),
                   error = function(e) e)
    secs <- proc.time()[["elapsed"]] - t0
    if (inherits(ts, "error")) {
      rows[[length(rows) + 1L]] <- data.frame(
        draw = d, criterion = crit, failed = TRUE, message = conditionMessage(ts), seconds = secs,
        r_hat = NA, coverage = NA, all_covered = NA, within_tol = NA, all_within_tol = NA,
        max_se_over_eps = NA, mean_se_over_eps = NA, min_eig_bread = NA, stage1_converged = NA,
        final_converged = NA, stage1_contacts = NA, final_contacts = NA, final_pg = NA)
      next
    }
    V <- target_covariance(ts$final, ts$sandwich, spec, "difficulty")
    se <- sqrt(pmax(diag(V), 0))
    err <- target_value(ts$final$eta, spec, "difficulty") - b_full
    rows[[length(rows) + 1L]] <- data.frame(
      draw = d, criterion = crit, failed = FALSE, message = "", seconds = secs,
      r_hat = ts$r_hat, coverage = mean(abs(err) <= z * se), all_covered = all(abs(err) <= z * se),
      within_tol = mean(abs(err) <= z * eps), all_within_tol = all(abs(err) <= z * eps),
      max_se_over_eps = max(se) / eps, mean_se_over_eps = mean(se) / eps,
      min_eig_bread = ts$sandwich$min_eig_bread,
      stage1_converged = ts$stage1$converged, final_converged = ts$final$converged,
      stage1_contacts = ts$stage1$boundary_contacts, final_contacts = ts$final$boundary_contacts,
      final_pg = ts$final$projected_gradient_inf)
    items_out[[length(items_out) + 1L]] <- data.frame(draw = d, criterion = crit,
                                                      item = seq_along(err), error = err, se = se)
  }
}
saveRDS(list(cell = cells[cell, ], dataset = ds, r1 = r1, eps = eps,
             full = list(converged = full$converged, contacts = full$boundary_contacts,
                         pg = full$projected_gradient_inf, seconds = full$elapsed),
             pilot = list(converged = pilot$converged, contacts = pilot$boundary_contacts),
             draws = do.call(rbind, rows),
             items = do.call(rbind, items_out)), file)
cat(sprintf("cell %d dataset %d r1 %d: %d draws done\n", cell, ds, r1, n_draws))
