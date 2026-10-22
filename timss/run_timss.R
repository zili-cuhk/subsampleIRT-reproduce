# Pooled TIMSS 2023 two-domain (mathematics, science) multi-group penalized
# mixed 2PL/3PL calibration and target-specific subsampling.
#   Rscript timss/run_timss.R <grade> full        # pilot, warm full fit, full-data penalty path
#   Rscript timss/run_timss.R <grade> cold        # full fit from the default start (timing)
#   Rscript timss/run_timss.R <grade> rep <k>     # one computational repetition
#   Rscript timss/run_timss.R <grade> path <k>    # subsample penalty path (one draw)
# Model: between-item two-dimensional model, multiple-choice items 3PL with the
# Beta guessing penalty, other one-point items 2PL, log-normal discrimination
# penalty, correlated domains, country-specific latent means (centered at
# their average by default; see below), 11 Gauss-Hermite nodes per dimension,
# SENWGT base weights.
# Sampling probabilities keep each country's total weight (stratified).

source("R/mirt_subsampling_core.R")
source("studies/config.R")
args <- commandArgs(trailingOnly = TRUE)
grade <- as.integer(args[1]); mode <- args[2]
gtag <- paste0("G", grade)
dat <- readRDS(sprintf("output/timss/timss2023_%s_2domain.rds", gtag))
# Latent scale: "sum_zero" (default) centers the country means at their
# SENWGT-weighted average (equal country weights), as in the international
# TIMSS metric; "reference" fixes the first country's mean at 0. Set with the
# environment variable TIMSS_MEANS.
mean_constraint <- Sys.getenv("TIMSS_MEANS", "sum_zero")
out_dir <- file.path("output/timss", if (mean_constraint == "sum_zero") paste0(gtag, "_sumzero") else gtag)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
resp <- prepare_responses(dat$Y, group = dat$group, block = dat$block)
w <- dat$weight
N <- resp$n; G <- length(dat$country)
spec <- mirt_spec(dat$dimension, dat$free_guessing, D = 2L, G = G,
                  mean_constraint = mean_constraint,
                  group_mass = tapply(w, factor(dat$group, levels = seq_len(G)), sum))
quad <- gh_normal_product(11L, 2L)
pen <- study_penalty()                      # guessing 0.005, log-discrimination 0.001
ctrl <- fit_controls                        # factr 1e5, pgtol 1e-8, maxit 2000
chunk <- 5000L
r0 <- 10000L; r <- 30000L
guess_path <- c(0.002, 0.005, 0.010, 0.020)
cat(sprintf("grade %d: N = %d, J = %d (MC %d), countries = %d, p = %d, means: %s\n",
            grade, N, spec$J, spec$nF, G, spec$p, mean_constraint))

pilot_fit <- function(seed) {
  set.seed(seed)
  idx0 <- sample.int(N, r0, replace = TRUE)
  sub0 <- subset_resp(resp, idx0)
  do.call(fit_mirt, c(list(sub0, spec, quad, pen, omega = w[idx0], chunk = chunk), ctrl))
}
keep_fit <- function(f) f[intersect(names(f), c("eta", "elapsed", "evaluations", "boundary_contacts",
                                                 "projected_gradient_inf", "objective", "converged"))]

if (mode %in% c("full", "cold")) {
  # Resumable: every stage is saved, and a resubmitted job skips finished
  # stages (the queue limit is 24 h). "cold" runs only the default-start fit,
  # so it can run as a separate job in parallel with "full".
  stage <- function(name, expr) {
    f <- file.path(out_dir, paste0(name, ".rds"))
    if (file.exists(f)) return(readRDS(f))
    val <- expr; saveRDS(val, f); val
  }
  if (mode == "cold") {
    stage("full_cold", do.call(fit_mirt, c(list(resp, spec, quad, pen, omega = w,
                                                 chunk = chunk), ctrl)))
    quit(save = "no")
  }
  pilot <- stage("full_pilot", pilot_fit(20261400L))
  warm <- stage("full_warm", do.call(fit_mirt, c(list(resp, spec, quad, pen, omega = w,
                                                       start = pilot$eta, chunk = chunk), ctrl)))
  # full-data guessing-penalty path, warm-started outwards from the warm fit
  path <- list(); path[["0.005"]] <- keep_fit(warm)
  for (side in list(c(0.002), c(0.010, 0.020))) {
    prev <- warm$eta
    for (s in side) {
      f <- stage(sprintf("full_path_%g", s),
                 keep_fit(do.call(fit_mirt, c(list(resp, spec, quad, study_penalty(s), omega = w,
                                                    start = prev, chunk = chunk), ctrl))))
      path[[as.character(s)]] <- f
      prev <- f$eta
    }
  }
  cold_file <- file.path(out_dir, "full_cold.rds")
  saveRDS(list(pilot = keep_fit(pilot), warm = keep_fit(warm),
               cold = if (file.exists(cold_file)) keep_fit(readRDS(cold_file)) else NULL,
               path = path[as.character(guess_path)], N = N, J = spec$J, nF = spec$nF,
               G = G, p = spec$p, country = dat$country),
          file.path(out_dir, "full_summary.rds"))
  quit(save = "no")
}

if (mode == "rep") {
  k <- as.integer(args[3])
  file <- file.path(out_dir, sprintf("rep_%03d.rds", k))
  if (file.exists(file)) quit(save = "no")
  full <- readRDS(file.path(out_dir, "full_warm.rds"))
  pilot <- pilot_fit(20261500L + k)
  des <- design_from_pilot(pilot$eta, resp, spec, quad, pen, base_weights = w,
                           targets = c("difficulty", "guessing", "correlation", "mean", "joint"),
                           strata = dat$group, chunk = chunk)
  probs <- c(list(uniform = des$uniform, stratified_uniform = des$stratified_uniform),
             lapply(des$designs, `[[`, "probability"))
  families <- c("difficulty", "discrimination", "guessing", "correlation", "mean")
  rows <- list(); infer <- list()
  for (m in names(probs)) {
    set.seed(20261600L + k)
    idx <- draw_indices(r, probs[[m]])
    f <- do.call(fit_ipw, c(list(resp, idx, probs[[m]], w, spec, quad, pen, pilot$eta,
                                 chunk = chunk), ctrl))
    loss <- vapply(c(families, "joint"), function(fam) {
      mean((target_value(f$eta, spec, fam) - target_value(full$eta, spec, fam))^2)
    }, numeric(1))
    rows[[m]] <- data.frame(rep = k, method = m, family = names(loss), mse = loss,
                            seconds = f$elapsed, evaluations = f$evaluations,
                            contacts = f$boundary_contacts,
                            projected_gradient = f$projected_gradient_inf)
    if (m %in% c("stratified_uniform", "joint")) {
      sw <- sandwich_ipw(f, resp, spec, quad, pen, chunk = chunk, hessian = "forward")
      for (fam in families) {
        V <- target_covariance(f, sw, spec, fam)
        est <- target_value(f$eta, spec, fam); ref <- target_value(full$eta, spec, fam)
        infer[[paste(m, fam)]] <- data.frame(rep = k, method = m, family = fam,
                                             coord = seq_along(est), error = est - ref,
                                             se = sqrt(pmax(diag(V), 0)))
      }
    }
  }
  saveRDS(list(rep = k, loss = do.call(rbind, rows), inference = do.call(rbind, infer),
               pilot_seconds = pilot$elapsed, pilot_evaluations = pilot$evaluations,
               score_seconds = des$score_seconds, probability_seconds = des$probability_seconds,
               planning = lapply(des$designs, function(d)
                 c(opt = sum(d$planning_nu2), strat = sum(d$planning_nu2_stratified_uniform),
                   unif = sum(d$planning_nu2_uniform)))),
          file)
  quit(save = "no")
}

if (mode == "path") {
  # One joint-target draw reused along the guessing-penalty path (amortized
  # fitting); compared with the full-data path from mode "full".
  k <- as.integer(args[3])
  file <- file.path(out_dir, sprintf("path_%03d.rds", k))
  if (file.exists(file)) quit(save = "no")
  fs <- readRDS(file.path(out_dir, "full_summary.rds"))
  t0 <- proc.time()[["elapsed"]]
  pilot <- pilot_fit(20261700L + k)
  des <- design_from_pilot(pilot$eta, resp, spec, quad, pen, base_weights = w,
                           targets = "joint", strata = dat$group, chunk = chunk)
  t_design <- proc.time()[["elapsed"]] - t0
  set.seed(20261800L + k)
  prob <- des$designs$joint$probability
  idx <- draw_indices(r, prob)
  steps <- lapply(guess_path, function(s) list(penalty = study_penalty(s), spec = spec))
  # same order as the full-data path: the design penalty first, then outwards
  run <- function(sel, start) fit_path(resp, idx, prob, w, quad, steps[sel], start, spec,
                                       chunk = chunk, factr = ctrl$factr, pgtol = ctrl$pgtol,
                                       maxit = ctrl$maxit)
  f_mid <- run(2L, pilot$eta)
  f_lo <- run(1L, f_mid[[1]]$eta)
  f_hi <- run(3:4, f_mid[[1]]$eta)
  fits <- c(f_mid, f_lo, f_hi)
  order_path <- c(2L, 1L, 3L, 4L)
  res <- do.call(rbind, lapply(seq_along(order_path), function(l) {
    s <- guess_path[order_path[l]]; ref <- fs$path[[as.character(s)]]
    data.frame(rep = k, strength = s, seconds = fits[[l]]$elapsed,
               evaluations = fits[[l]]$evaluations,
               full_seconds = ref$elapsed, full_evaluations = ref$evaluations,
               mse_joint = mean((target_value(fits[[l]]$eta, spec, "joint") -
                                 target_value(ref$eta, spec, "joint"))^2),
               mse_guessing = mean((target_value(fits[[l]]$eta, spec, "guessing") -
                                    target_value(ref$eta, spec, "guessing"))^2))
  }))
  saveRDS(list(rep = k, path = res, design_seconds = t_design,
               pilot_seconds = pilot$elapsed, score_seconds = des$score_seconds), file)
}
