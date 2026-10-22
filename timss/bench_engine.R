# Time one objective+gradient evaluation per engine at the full-data
# estimate, on the full data and on uniform subsamples.
#   Rscript timss/bench_engine.R <grade>
source("R/mirt_subsampling_core.R")
source("studies/config.R")
grade <- as.integer(commandArgs(trailingOnly = TRUE)[1])
gtag <- paste0("G", grade)
dat <- readRDS(sprintf("output/timss/timss2023_%s_2domain.rds", gtag))
resp <- prepare_responses(dat$Y, group = dat$group, block = dat$block)
w <- dat$weight; N <- resp$n
spec <- mirt_spec(dat$dimension, dat$free_guessing, D = 2L, G = length(dat$country))
quad <- gh_normal_product(11L, 2L)
pen <- study_penalty()
eta <- readRDS(file.path("output/timss", gtag, "full_warm.rds"))$eta
time_eval <- function(rsp, om, eng, reps) {
  old <- options(mirt.engine = eng); on.exit(options(old))
  evaluate_mirt(eta, rsp, om, sum(om), spec, quad, pen, chunk = 5000L)   # builds caches
  t0 <- proc.time()[["elapsed"]]
  for (i in seq_len(reps)) e <- evaluate_mirt(eta, rsp, om, sum(om), spec, quad, pen, chunk = 5000L)
  c(seconds = (proc.time()[["elapsed"]] - t0) / reps, objective = e$objective)
}
set.seed(1)
out <- list()
for (n in c(N, 60000L, 30000L, 10000L)) {
  if (n == N && identical(Sys.getenv("BENCH_SKIP_FULL"), "1")) next
  idx <- if (n == N) seq_len(N) else sample.int(N, n, replace = TRUE)
  rsp <- if (n == N) resp else subset_resp(resp, idx)
  for (eng in c("dense", "sparse", "auto")) {
    tt <- time_eval(rsp, w[idx], eng, if (n == N) 3L else 10L)
    out[[length(out) + 1L]] <- data.frame(n = n, engine = eng, seconds = tt[["seconds"]],
                                          objective = tt[["objective"]])
    cat(sprintf("n = %7d  %-6s  %.3f s/eval  obj %.10f\n", n, eng, tt[["seconds"]], tt[["objective"]]))
  }
}
dir.create(file.path("output/timss", gtag), showWarnings = FALSE)
write.csv(do.call(rbind, out), file.path("output/timss", gtag, "bench_engine.csv"), row.names = FALSE)

# Profile the per-evaluation fixed cost on a small subsample (sparse engine).
set.seed(2)
idx <- sample.int(N, 10000L, replace = TRUE)
rsp <- subset_resp(resp, idx)
options(mirt.engine = "sparse")
evaluate_mirt(eta, rsp, w[idx], sum(w[idx]), spec, quad, pen)
pf <- file.path("output/timss", gtag, "bench_profile.out")
Rprof(pf, interval = 0.002)
for (i in 1:20) evaluate_mirt(eta, rsp, w[idx], sum(w[idx]), spec, quad, pen)
Rprof(NULL)
sp <- summaryRprof(pf)
cat("\nself time (top 15):\n"); print(head(sp$by.self, 15))
cat("\ntotal time (top 15):\n"); print(head(sp$by.total, 15))
