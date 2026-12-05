# Cost of variance estimation in the TIMSS application.
#   Rscript timss/run_timss_variance_timing.R <grade> <k> [full]
# Repeats repetition k of `run_timss.R <grade> rep <k>` for the joint-target
# design (same pilot seed, design and final draw), refits the final estimate
# and times
#   forward-difference Hessian on all r = 30,000 draws plus the scores
#     (the variance computation used for the reported intervals)
#   forward-difference Hessian on the first r_h draws, used as the bread of
#     the sandwich on all r draws, for each r_h in R_HESSIAN
#     (default 2000,5000,10000)
# and records, for every parameter family, the ratio of the standard errors
# from each sub-Hessian to those from the Hessian on all draws.
# With the optional third argument "full", it also times the forward-difference
# Hessian of the full-data criterion at the full-data estimate, as needed for
# population standard errors from a full-data fit (about one hour at grade 4).
# Uses the latent-scale convention of run_timss.R (TIMSS_MEANS, default sum_zero)
# and needs output/timss/<G>_sumzero/full_warm.rds from the "full" mode.

source("R/mirt_subsampling_core.R")
source("studies/config.R")
args <- commandArgs(trailingOnly = TRUE)
grade <- as.integer(args[1]); k <- as.integer(args[2])
do_full <- length(args) >= 3 && args[3] == "full"
gtag <- paste0("G", grade)
dat <- readRDS(sprintf("output/timss/timss2023_%s_2domain.rds", gtag))
mean_constraint <- Sys.getenv("TIMSS_MEANS", "sum_zero")
out_dir <- file.path("output/timss", if (mean_constraint == "sum_zero") paste0(gtag, "_sumzero") else gtag)
resp <- prepare_responses(dat$Y, group = dat$group, block = dat$block)
w <- dat$weight
N <- resp$n; G <- length(dat$country)
spec <- mirt_spec(dat$dimension, dat$free_guessing, D = 2L, G = G,
                  mean_constraint = mean_constraint,
                  group_mass = tapply(w, factor(dat$group, levels = seq_len(G)), sum))
quad <- gh_normal_product(11L, 2L)
pen <- study_penalty()
ctrl <- fit_controls
chunk <- 5000L
r0 <- 10000L; r <- 30000L
r_h_set <- as.integer(strsplit(Sys.getenv("R_HESSIAN", "2000,5000,10000"), ",")[[1]])
tm <- function() proc.time()[["elapsed"]]
file <- file.path(out_dir, sprintf("variance_timing2_%03d.rds", k))
if (file.exists(file)) quit(save = "no")
cat(sprintf("grade %d: N = %d, p = %d, r = %d, r_h = %s\n", grade, N, spec$p, r,
            paste(r_h_set, collapse = ", ")))

# Same pilot, design and draw as run_timss.R (mode "rep", repetition k)
set.seed(20261500L + k)
idx0 <- sample.int(N, r0, replace = TRUE)
pilot <- do.call(fit_mirt, c(list(subset_resp(resp, idx0), spec, quad, pen,
                                  omega = w[idx0], chunk = chunk), ctrl))
des <- design_from_pilot(pilot$eta, resp, spec, quad, pen, base_weights = w,
                         targets = "joint", strata = dat$group, chunk = chunk)
prob <- des$designs$joint$probability
set.seed(20261600L + k)
idx <- draw_indices(r, prob)
fit <- do.call(fit_ipw, c(list(resp, idx, prob, w, spec, quad, pen, pilot$eta,
                               chunk = chunk), ctrl))

t0 <- tm()
sw_all <- sandwich_ipw(fit, resp, spec, quad, pen, chunk = chunk, hessian = "forward")
t_all <- tm() - t0

fams <- c("difficulty", "discrimination", "guessing", "correlation", "mean")
se_of <- function(sw) {
  out <- lapply(fams, function(f) sqrt(pmax(diag(target_covariance(fit, sw, spec, f)), 0)))
  names(out) <- fams
  out
}
se_all <- se_of(sw_all)
sub_results <- lapply(r_h_set, function(r_h) {
  sel <- seq_len(r_h)
  sub_h <- subset_resp(resp, idx[sel])
  om_h <- fit$omega[sel]
  norm_h <- r_h * fit$W
  t0 <- tm()
  H <- numerical_hessian(function(e) evaluate_mirt(e, sub_h, om_h, norm_h, spec, quad, pen,
                                                   chunk)$gradient, fit$eta, type = "forward")
  t_h <- tm() - t0
  t0 <- tm()
  sw <- sandwich_ipw(fit, resp, spec, quad, pen, chunk = chunk, bread = H)
  t_s <- tm() - t0
  se <- se_of(sw)
  ratio <- lapply(fams, function(f) se[[f]] / se_all[[f]])
  names(ratio) <- fams
  list(r_h = r_h, hessian_seconds = t_h, scores_seconds = t_s, se_ratio = ratio,
       min_eig = min(eigen(H, symmetric = TRUE, only.values = TRUE)$values))
})

t_full_hessian <- NA_real_
if (do_full) {
  full <- readRDS(file.path(out_dir, "full_warm.rds"))
  t0 <- tm()
  Hf <- numerical_hessian(function(e) evaluate_mirt(e, resp, w, sum(w), spec, quad, pen,
                                                    chunk)$gradient, full$eta, type = "forward")
  t_full_hessian <- tm() - t0
  rm(Hf)
}

saveRDS(list(grade = grade, k = k, N = N, p = spec$p, r = r,
             pilot_seconds = pilot$elapsed, score_seconds = des$score_seconds,
             probability_seconds = des$probability_seconds,
             final_fit_seconds = fit$elapsed, variance_all_seconds = t_all,
             min_eig_all = sw_all$min_eig_bread, sub = sub_results,
             full_data_hessian_seconds = t_full_hessian), file)
cat(sprintf("TIMSS variance timing: all-draw Hessian %.0f s; sub-Hessians %s s; full-data Hessian %s s\n",
            t_all, paste(sprintf("%d: %.0f", r_h_set, sapply(sub_results, `[[`, "hessian_seconds")),
                         collapse = ", "), format(round(t_full_hessian))))
