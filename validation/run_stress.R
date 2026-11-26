# Stress test of the Study A procedure under less structured conditions.
#   Rscript validation/run_stress.R <variant> <rep_first> <rep_last>
# Variants (D = 2, N = 50,000, three-booklet design, r0 = 2,000,
# r in {5,000, 10,000}, lower bound 0.10/N unless stated):
#   a    item parameters drawn independently for every dataset (difficulty
#        N(0, 1) truncated to [-2.5, 2.5], discrimination exp{N(0, 0.35^2)}
#        truncated to [0.4, 3], free guessing on a random two thirds of the
#        items with c ~ U(0.05, 0.30)), log-normal base weights (sd 0.7),
#        normal abilities with correlation 0.5, 12 items per dimension
#   b    as a, but 6 items per dimension, correlation 0.3 and skewed
#        abilities (standardized chi-square(4) margins, then correlated)
#   sens as a, r = 5,000, with pilot size 1,000 or 5,000 and lower bound
#        0.01/N or 0.50/N (one factor at a time)
# Records failures and boundary contacts of full, pilot and final fits
# separately, own- and cross-target errors, and conditional coverage.

source("R/mirt_subsampling_core.R")
source("studies/config.R")
args <- commandArgs(trailingOnly = TRUE)
variant <- args[1]; reps <- as.integer(args[2]):as.integer(args[3])
D <- 2L; N <- 50000L
per_dim <- if (variant == "b") 6L else 12L
rho <- if (variant == "b") 0.3 else 0.5
out_dir <- file.path("output/validation/stress", variant)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
quad <- gh_normal_product(11L, D)
pen <- study_penalty(0.005)
vcell <- c(a = 61L, b = 62L, sens = 61L)[[variant]]   # seed cell numbers outside Studies A-C
z <- qnorm(0.975)

gen_items <- function() {
  J <- D * per_dim
  b <- pmin(pmax(rnorm(J), -2.5), 2.5)
  a <- pmin(pmax(exp(rnorm(J, 0, 0.35)), 0.4), 3)
  free <- seq_len(J) %in% sample.int(J, round(2 * J / 3))
  data.frame(dim = rep(seq_len(D), each = per_dim), difficulty = b, discrimination = a,
             guessing = ifelse(free, runif(J, 0.05, 0.30), 0), free = free)
}
gen_theta <- function(n, R) {
  Z <- if (variant == "b") matrix((rchisq(n * D, 4) - 4) / sqrt(8), n, D) else matrix(rnorm(n * D), n, D)
  Z %*% chol(R)
}
gen_responses <- function(items, theta, booklets) {
  x <- sweep(sweep(theta[, items$dim, drop = FALSE], 2L, items$discrimination, "*"), 2L,
             items$discrimination * items$difficulty, "-")
  P <- sweep(sweep(plogis(x), 2L, 1 - items$guessing, "*"), 2L, items$guessing, "+")
  Y <- matrix(rbinom(length(P), 1L, P), nrow(theta), nrow(items))
  form <- sample.int(length(booklets), nrow(theta), replace = TRUE)
  for (k in seq_along(booklets)) Y[form == k, setdiff(seq_len(nrow(items)), booklets[[k]])] <- NA
  list(Y = Y, form = form)
}
fit_info <- function(f) data.frame(converged = f$converged, contacts = f$boundary_contacts,
                                   pg = f$projected_gradient_inf)

for (rep in reps) {
  file <- file.path(out_dir, sprintf("rep_%03d.rds", rep))
  if (file.exists(file)) next
  set.seed(study_seed("A", vcell, rep, "data"))
  items <- gen_items()
  R <- matrix(c(1, rho, rho, 1), 2)
  sim <- gen_responses(items, gen_theta(N, R), study_booklets(D, per_dim))
  resp <- prepare_responses(sim$Y); form <- sim$form
  w <- exp(rnorm(N, 0, 0.7)); w <- w / mean(w)
  spec <- mirt_spec(items$dim, items$free, D = D)
  full <- tryCatch(do.call(fit_mirt_multistart, c(list(resp, spec, quad, pen, omega = w,
                   starts = deterministic_starts(resp, w, spec, pen)), fit_controls)), error = function(e) e)
  if (inherits(full, "error")) { saveRDS(list(rep = rep, failed = "full", message = conditionMessage(full)), file); next }
  settings <- if (variant == "sens") data.frame(r0 = c(1000L, 5000L, 2000L, 2000L), lb = c(0.10, 0.10, 0.01, 0.50), r = 5000L)
              else data.frame(r0 = 2000L, lb = 0.10, r = c(5000L, 10000L))
  targets <- c("difficulty", "guessing", "correlation", "joint")
  families <- c("difficulty", "discrimination", "guessing", "correlation")
  loss <- list(); infer <- list(); fits <- list(cbind(stage = "full", fit_info(full)))
  for (si in seq_len(nrow(settings))) {
    st <- settings[si, ]
    set.seed(study_seed("A", vcell, rep, "pilot") + st$r0)
    idx0 <- sample.int(N, st$r0, replace = TRUE)
    pilot <- tryCatch(do.call(fit_mirt, c(list(subset_resp(resp, idx0), spec, quad, pen, omega = w[idx0]),
                      fit_controls)), error = function(e) e)
    if (inherits(pilot, "error")) { fits[[length(fits) + 1L]] <- data.frame(stage = "pilot", converged = FALSE, contacts = NA, pg = NA); next }
    fits[[length(fits) + 1L]] <- cbind(stage = "pilot", fit_info(pilot))
    des <- design_from_pilot(pilot$eta, resp, spec, quad, pen, w, targets, strata = form,
                             lower_bound_factor = st$lb)
    probs <- c(list(uniform = des$uniform, stratified_uniform = des$stratified_uniform),
               lapply(des$designs, `[[`, "probability"))
    for (m in names(probs)) {
      set.seed(study_seed("A", vcell, rep, "final") + si)
      idx <- draw_indices(st$r, probs[[m]])
      f <- tryCatch(do.call(fit_ipw, c(list(resp, idx, probs[[m]], w, spec, quad, pen, pilot$eta),
                    fit_controls)), error = function(e) e)
      if (inherits(f, "error")) { fits[[length(fits) + 1L]] <- data.frame(stage = paste("final", m), converged = FALSE, contacts = NA, pg = NA); next }
      fits[[length(fits) + 1L]] <- cbind(stage = paste("final", m), fit_info(f))
      for (fam in c(families, "joint")) {
        e <- target_value(f$eta, spec, fam) - target_value(full$eta, spec, fam)
        loss[[length(loss) + 1L]] <- data.frame(setting = si, r0 = st$r0, lb = st$lb, r = st$r,
                                                method = m, family = fam, mse = mean(e^2))
      }
      if (variant != "sens" && m %in% c("stratified_uniform", "joint")) {
        sw <- tryCatch(sandwich_ipw(f, resp, spec, quad, pen), error = function(e) e)
        if (inherits(sw, "error")) next
        for (fam in families) {
          V <- target_covariance(f, sw, spec, fam); se <- sqrt(pmax(diag(V), 0))
          e <- target_value(f$eta, spec, fam) - target_value(full$eta, spec, fam)
          infer[[length(infer) + 1L]] <- data.frame(setting = si, r = st$r, method = m, family = fam,
                                                    coord = seq_along(e), error = e, se = se,
                                                    min_eig_bread = sw$min_eig_bread)
        }
      }
    }
  }
  saveRDS(list(rep = rep, variant = variant, items = items,
               loss = do.call(rbind, loss), inference = if (length(infer)) do.call(rbind, infer) else NULL,
               fits = do.call(rbind, fits),
               planning = do.call(rbind, lapply(names(des$designs), function(tg) data.frame(
                 target = tg, opt = sum(des$designs[[tg]]$planning_nu2),
                 strat = sum(des$designs[[tg]]$planning_nu2_stratified_uniform))))), file)
  cat(sprintf("stress %s rep %d done\n", variant, rep))
}
