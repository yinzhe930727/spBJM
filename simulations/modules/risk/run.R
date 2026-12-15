# The shared cohort is generated once per marker count and repetition.
# Fitting routines receive only the observed records, never true event times.
source("modules/risk/load.R")
args <- commandArgs(TRUE)
if (length(args) < 3) stop("Usage: Rscript modules/risk/run.R K replication method [--generate-only]")
K <- as.integer(args[1])
replication <- as.integer(args[2])
method <- args[3]
stopifnot(K %in% c(1, 5), replication %in% 1:100, method %in% r49_protocol$methods)
r49_set_K(K)
dir.create("results/risk/cohorts", recursive = TRUE, showWarnings = FALSE)
cohort_path <- sprintf("results/risk/cohorts/K%d_rep%03d.rds", K, replication)
if (!file.exists(cohort_path)) {
  cohort <- r49_generate_shared_cohort(replication, K)
  cohort$train <- prediction_affine_transform(cohort$train)$simulation
  cohort$test <- prediction_affine_transform(cohort$test)$simulation
  cohort$amendment <- "marker1 x2 coefficient = 3.608 + 2.392 u"
  tmp <- tempfile(tmpdir = dirname(cohort_path))
  saveRDS(cohort, tmp)
  if (!file.rename(tmp, cohort_path)) stop("Could not save the shared cohort")
} else {
  cohort <- readRDS(cohort_path)
}
stopifnot(cohort$K == K, cohort$replication == replication, cohort$amendment == "marker1 x2 coefficient = 3.608 + 2.392 u")
if ("--generate-only" %in% args) {
  cat("Verified deterministic cohort:", cohort_path, "\n")
  quit(save = "no")
}
if (method == "JMbayes2") stopifnot(as.character(packageVersion("JMbayes2")) == "0.6.0")
r49_read_shared_cohort <- function(...) {
  x <- cohort
  x$cohort_file_sha256 <- r49_sha256_file(cohort_path)
  x$train <- observed_only(x$train)
  x$test <- observed_only(x$test)
  x
}
dir.create("results/risk/fits", recursive = TRUE, showWarnings = FALSE)
path <- sprintf("results/risk/fits/K%d_rep%03d_%s.rds", K, replication, method)
if (file.exists(path)) {
  previous <- readRDS(path)
  stopifnot(previous$K == K, previous$replication == replication, previous$method_key == method)
  message("Reusing ", path)
  quit(save = "no")
}
ans <- r49_run_method("results/risk", method, replication, "reviewer", "portable-sources", K)
tmp <- tempfile(tmpdir = dirname(path))
ans$software <- fit_environment()
saveRDS(ans, tmp)
stopifnot(file.rename(tmp, path))
cat("Saved", path, "status:", ans$method$status, "\n")
