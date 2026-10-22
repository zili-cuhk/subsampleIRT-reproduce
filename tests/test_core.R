# Self-test for R/mirt_subsampling_core.R. Run from the package root:
#   Rscript tests/test_core.R [path/to/legacy_project/R]
# The optional argument points to the original study's R directory and adds a
# D = 1 equivalence check against irt_unified_penalized_mml_core.R.
# A numpy port of the same formulas passed checks 1-3 and 5-6 (gradient error
# about 1e-9, score identity about 1e-16, sandwich/empirical SD ratio 0.95).

args <- commandArgs(trailingOnly = TRUE)
source("R/mirt_subsampling_core.R")
source("studies/config.R")
set.seed(20261021)
results <- list()
record <- function(name, value, tol) {
  ok <- is.finite(value) && value <= tol
  results[[length(results) + 1L]] <<- data.frame(check = name, value = value,
                                                 tolerance = tol, pass = ok)
  cat(sprintf("%-45s %12.3e  %s\n", name, value, if (ok) "PASS" else "FAIL"))
}

small_setup <- function(D, N = 3000L, booklets = FALSE) {
  items <- study_items(D, per_dim = 6L)
  R <- study_correlation(D)
  bk <- if (booklets) study_booklets(D, per_dim = 6L) else NULL
  sim <- simulate_mirt(N, items, R, bk)
  spec <- mirt_spec(items$dim, items$free, D = D)
  list(items = items, R = R, resp = prepare_responses(sim$Y), spec = spec,
       quad = gh_normal_product(7L, D), form = sim$form)
}

# 1-2. Analytic gradient vs finite differences; gradient = -sum(omega u)/norm + grad P
for (D in 1:3) {
  s <- small_setup(D, booklets = (D == 2L))
  pen <- study_penalty()
  eta <- true_eta(s$items, s$R, s$spec) + rnorm(s$spec$p, 0, 0.05)
  omega <- runif(s$resp$n, 0.5, 2)
  norm <- 1.7 * sum(omega)
  ev <- evaluate_mirt(eta, s$resp, omega, norm, s$spec, s$quad, pen)
  fd <- vapply(seq_len(s$spec$p), function(k) {
    e <- numeric(s$spec$p); e[k] <- 1e-6
    (evaluate_mirt(eta + e, s$resp, omega, norm, s$spec, s$quad, pen)$objective -
       evaluate_mirt(eta - e, s$resp, omega, norm, s$spec, s$quad, pen)$objective) / 2e-6
  }, numeric(1L))
  U <- person_scores(eta, s$resp, s$spec, s$quad, chunk = 700L)  # exercises chunking
  g2 <- -colSums(U * omega) / norm + penalty_value(eta, s$spec, pen)$gradient
  record(sprintf("D=%d gradient vs finite difference", D), max(abs(ev$gradient - fd)), 1e-6)
  record(sprintf("D=%d gradient vs summed scores", D), max(abs(ev$gradient - g2)), 1e-10)
}

# 2a. Column subsetting: persons sorted by booklet, small chunks (D = 2)
{
  s2 <- small_setup(2L, booklets = TRUE)
  ord <- order(s2$form)
  resp_s <- list(Yo = s2$resp$Yo[ord, ], M = s2$resp$M[ord, ], n = s2$resp$n, J = s2$resp$J,
                 block = s2$form[ord])
  pen <- study_penalty()
  eta <- true_eta(s2$items, s2$R, s2$spec) + rnorm(s2$spec$p, 0, 0.05)
  omega <- runif(s2$resp$n, 0.5, 2)
  resp_nb <- resp_s; resp_nb$block <- NULL
  e_full <- evaluate_mirt(eta, resp_nb, omega, sum(omega), s2$spec, s2$quad, pen, chunk = 1e6L)
  e_chunk <- evaluate_mirt(eta, resp_s, omega, sum(omega), s2$spec, s2$quad, pen, chunk = 50L)
  U_full <- person_scores(eta, resp_nb, s2$spec, s2$quad, chunk = 1e6L)
  U_chunk <- person_scores(eta, resp_s, s2$spec, s2$quad, chunk = 50L)
  record("sorted booklets: objective/gradient chunked", max(abs(c(e_full$objective - e_chunk$objective,
                                                                    e_full$gradient - e_chunk$gradient))), 1e-10)
  record("sorted booklets: scores chunked", max(abs(U_full - U_chunk)), 1e-10)
}

# 2b. Multi-group latent means (D = 2, G = 3): gradient and score identity
{
  items <- study_items(2L, per_dim = 6L)
  R <- study_correlation(2L)
  sim <- simulate_mirt(3000L, items, R, study_booklets(2L, per_dim = 6L))
  grp <- sample.int(3L, 3000L, replace = TRUE)
  resp_g <- prepare_responses(sim$Y, grp)
  spec_g <- mirt_spec(items$dim, items$free, D = 2L, G = 3L)
  quad_g <- gh_normal_product(7L, 2L)
  pen <- study_penalty()
  eta <- c(true_eta(items, R, mirt_spec(items$dim, items$free, D = 2L)),
           c(0.3, -0.2, -0.4, 0.1)) + rnorm(spec_g$p, 0, 0.05)
  omega <- runif(3000L, 0.5, 2); norm <- 1.3 * sum(omega)
  ev <- evaluate_mirt(eta, resp_g, omega, norm, spec_g, quad_g, pen)
  fd <- vapply(seq_len(spec_g$p), function(k) {
    e <- numeric(spec_g$p); e[k] <- 1e-6
    (evaluate_mirt(eta + e, resp_g, omega, norm, spec_g, quad_g, pen)$objective -
       evaluate_mirt(eta - e, resp_g, omega, norm, spec_g, quad_g, pen)$objective) / 2e-6
  }, numeric(1L))
  U <- person_scores(eta, resp_g, spec_g, quad_g, chunk = 500L)
  g2 <- -colSums(U * omega) / norm + penalty_value(eta, spec_g, pen)$gradient
  record("G=3 gradient vs finite difference", max(abs(ev$gradient - fd)), 1e-6)
  record("G=3 gradient vs summed scores", max(abs(ev$gradient - g2)), 1e-10)
  record("G=3 mean block vs finite difference", max(abs(ev$gradient - fd)[spec_g$idx_mu]), 1e-6)
}

# 2b'. Sum-to-zero group means (unequal masses): gradient, score identity and
#      the Jacobian of the reported means
{
  items <- study_items(2L, per_dim = 6L)
  R <- study_correlation(2L)
  sim <- simulate_mirt(3000L, items, R, study_booklets(2L, per_dim = 6L))
  grp <- sample.int(3L, 3000L, replace = TRUE)
  resp_z <- prepare_responses(sim$Y, grp)
  spec_z <- mirt_spec(items$dim, items$free, D = 2L, G = 3L, mean_constraint = "sum_zero",
                      group_mass = c(0.5, 0.3, 0.2))
  quad_z <- gh_normal_product(7L, 2L)
  pen <- study_penalty()
  eta <- c(true_eta(items, R, mirt_spec(items$dim, items$free, D = 2L)),
           c(0.3, -0.2, -0.4, 0.1)) + rnorm(spec_z$p, 0, 0.05)
  omega <- runif(3000L, 0.5, 2); norm <- 1.3 * sum(omega)
  ev <- evaluate_mirt(eta, resp_z, omega, norm, spec_z, quad_z, pen)
  fd <- vapply(seq_len(spec_z$p), function(k) {
    e <- numeric(spec_z$p); e[k] <- 1e-6
    (evaluate_mirt(eta + e, resp_z, omega, norm, spec_z, quad_z, pen)$objective -
       evaluate_mirt(eta - e, resp_z, omega, norm, spec_z, quad_z, pen)$objective) / 2e-6
  }, numeric(1L))
  U <- person_scores(eta, resp_z, spec_z, quad_z, chunk = 500L)
  g2 <- -colSums(U * omega) / norm + penalty_value(eta, spec_z, pen)$gradient
  record("sum-zero means: gradient vs finite difference", max(abs(ev$gradient - fd)), 1e-6)
  record("sum-zero means: gradient vs summed scores", max(abs(ev$gradient - g2)), 1e-10)
  mu <- parse_eta(eta, spec_z)$mu
  record("sum-zero means: weighted mean of mu", max(abs(colSums(mu * c(0.5, 0.3, 0.2)))), 1e-12)
  Gm <- target_jacobian(eta, spec_z, "mean")
  fdm <- vapply(seq_len(spec_z$p), function(k) {
    e <- numeric(spec_z$p); e[k] <- 1e-6
    (target_value(eta + e, spec_z, "mean") - target_value(eta - e, spec_z, "mean")) / 2e-6
  }, numeric(nrow(Gm)))
  record("sum-zero means: mean-target Jacobian", max(abs(Gm - fdm)), 1e-8)
}

# 2c. Sparse engine = dense engine (multi-group, booklets, weights; full data
#     and an IPW subsample with repeated indices)
{
  items <- study_items(2L, per_dim = 6L)
  R <- study_correlation(2L)
  sim <- simulate_mirt(3000L, items, R, study_booklets(2L, per_dim = 6L))
  grp <- sample.int(3L, 3000L, replace = TRUE)
  resp_e <- prepare_responses(sim$Y, grp, block = paste(grp, sim$form))
  spec_e <- mirt_spec(items$dim, items$free, D = 2L, G = 3L)
  quad_e <- gh_normal_product(7L, 2L)
  pen <- study_penalty()
  eta <- c(true_eta(items, R, mirt_spec(items$dim, items$free, D = 2L)),
           c(0.3, -0.2, -0.4, 0.1)) + rnorm(spec_e$p, 0, 0.05)
  omega <- runif(3000L, 0.5, 2)
  run_engine <- function(eng, rsp, om) {
    old <- options(mirt.engine = eng); on.exit(options(old))
    evaluate_mirt(eta, rsp, om, 1.3 * sum(om), spec_e, quad_e, pen, chunk = 97L)
  }
  ed <- run_engine("dense", resp_e, omega); es <- run_engine("sparse", resp_e, omega)
  record("sparse vs dense engine: objective/gradient",
         max(abs(c(ed$objective - es$objective, ed$gradient - es$gradient))), 1e-10)
  idx <- sample.int(3000L, 800L, replace = TRUE)
  sub <- subset_resp(resp_e, idx)
  ed <- run_engine("dense", sub, omega[idx]); es <- run_engine("sparse", sub, omega[idx])
  ea <- run_engine("auto", sub, omega[idx]); ea2 <- run_engine("auto", sub, omega[idx])  # cached
  record("sparse vs dense engine: IPW subsample",
         max(abs(c(ed$objective - es$objective, ed$gradient - es$gradient,
                   ea$gradient - ea2$gradient, ea$gradient - ed$gradient))), 1e-10)
}

# 3. Correlation map
phi <- c(0.3, -0.4, 0.7)
R3 <- corr_from_phi(phi, 3L)
record("CPC unit diagonal", max(abs(diag(R3) - 1)), 1e-12)
it <- study_items(3L, per_dim = 3L)
sp3 <- mirt_spec(it$dim, rep(FALSE, 9L), D = 3L)
record("CPC inverse map", max(abs(true_eta(transform(it, guessing = 0), R3, sp3)[sp3$idx_phi] - phi)), 1e-10)
cs <- complex_step_jacobian(function(p) corr_from_phi(p, 3L), phi)
fdR <- lapply(1:3, function(m) {
  e <- numeric(3); e[m] <- 1e-6
  (corr_from_phi(phi + e, 3L) - corr_from_phi(phi - e, 3L)) / 2e-6
})
record("dR/dphi complex step vs FD", max(mapply(function(a, b) max(abs(a - b)), cs$derivative, fdR)), 1e-8)

# 4. D = 1 equivalence with the original unified core
if (length(args) && nzchar(args[1])) {
  source(file.path(args[1], "irt_2pl_mml_core.R"))
  source(file.path(args[1], "irt_unified_penalized_mml_core.R"))
  s <- small_setup(1L)
  pen <- study_penalty()
  eta <- true_eta(s$items, s$R, s$spec)
  Yraw <- s$resp$Yo; Yraw[s$resp$M == 0] <- NA
  legacy_spec <- unified_model_spec(s$spec$J, s$spec$free_guessing, s$spec$fixed_guessing)
  legacy_pen <- default_3pl_penalty()
  ev_old <- make_unified_mml_evaluator(Yraw, normal_gauss_quadrature(7L), legacy_spec,
                                       rep(1, s$resp$n), NULL, legacy_pen)
  ev_new <- evaluate_mirt(eta, s$resp, rep(1, s$resp$n), s$resp$n, s$spec, s$quad, pen)
  record("D=1 objective vs original core", abs(ev_old$fn(eta) - ev_new$objective), 1e-10)
  record("D=1 gradient vs original core", max(abs(ev_old$gr(eta) - ev_new$gradient)), 1e-10)
}

# 5. Recovery (D = 2, booklets, N = 20,000)
items <- study_items(2L, per_dim = 9L)
R <- study_correlation(2L)
sim <- simulate_mirt(20000L, items, R, study_booklets(2L, per_dim = 9L))
spec <- mirt_spec(items$dim, items$free, D = 2L)
resp <- prepare_responses(sim$Y)
quad <- gh_normal_product(11L, 2L)
fit <- do.call(fit_mirt, c(list(resp, spec, quad, study_penalty()), fit_controls))
record("recovery: converged (0 = yes)", 1 - fit$converged, 0)
record("recovery: projected gradient", fit$projected_gradient_inf, 1e-5)
record("recovery: |rho_hat - 0.5|", abs(fit$parsed$correlation[2, 1] - 0.5), 0.03)
record("recovery: RMSE difficulty", sqrt(mean((fit$parsed$difficulty - items$difficulty)^2)), 0.25)
cat(sprintf("full fit: %.1f s, %d evaluations\n", fit$elapsed, fit$evaluations))

# 6. Sandwich vs repeated IPW draws on fixed data (correlation target)
des <- design_from_pilot(fit$eta, resp, spec, quad, study_penalty(),
                         targets = "correlation")
pi_r <- des$designs$correlation$probability
draws <- replicate(30L, {
  idx <- draw_indices(3000L, pi_r)
  f <- do.call(fit_ipw, c(list(resp, idx, pi_r, rep(1, resp$n), spec, quad,
                               study_penalty(), fit$eta), fit_controls))
  sw <- sandwich_ipw(f, resp, spec, quad, study_penalty())
  c(est = f$parsed$correlation[2, 1],
    se = sqrt(target_covariance(f, sw, spec, "correlation")[1, 1]))
})
ratio <- sd(draws["est", ]) / mean(draws["se", ])
record("sandwich: |empirical SD / mean SE - 1|", abs(ratio - 1), 0.35)
record("planning nu2 vs realized (ratio-1)",
       abs(des$designs$correlation$planning_nu2 / 3000 / mean(draws["se", ])^2 - 1), 0.5)

out <- do.call(rbind, results)
dir.create("tests/output", showWarnings = FALSE)
write.csv(out, "tests/output/test_core_results.csv", row.names = FALSE)
cat(sprintf("\n%d of %d checks passed\n", sum(out$pass), nrow(out)))
if (!all(out$pass)) quit(status = 1L)
