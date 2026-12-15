source("modules/future/scripts/core.R")
dir.create(file.path(out, "results", "replicates"), recursive = TRUE, showWarnings = FALSE)

cfg <- fb_config
cfg$quad_order <- 256L
cfg$fit_orders <- c(256L, 512L, 1024L)
cfg$prediction_orders <- c(256L, 512L, 1024L)
cfg$prediction_cdf_tolerance <- 1e-5
cfg$prediction_density_tolerance <- 1e-5
cfg$prediction_mean_tolerance <- 1e-4
# Preserve the original study's sample-size seed offsets (1000 and 3000).
jobs <- expand.grid(n = c(500L, 2000L), a = c(0, .5, 1, 2), replicate = 1:100)
jobs$seed <- 26110500L + ifelse(jobs$n == 500, 1000L, 3000L) + jobs$replicate
jobs$job_id <- with(jobs, sprintf("no_lts_a%g_n%d_r%03d", a, n, replicate))
protocol <- list(
  config = cfg, jobs = jobs, core_md5 = unname(tools::md5sum(file.path(out, "scripts/core.R"))),
  worker_md5 = unname(tools::md5sum(file.path(out, "scripts/worker.R"))),
  base_core_md5 = unname(tools::md5sum(file.path(out, "source/original_study_core.R"))),
  estimator = "splineBJM 0.1.16.9001; no LTS; estimated Weibull; linear continuation; shared IND RIS; HFS",
  target = "Original uncapped DGP; law Y(t)|complete H(2),U>t,V=.5; primary t6",
  reporting = "Plot all returned fitted densities at year 6, retaining qualification flags."
)
expected <- read.csv("reference_results/future/jobs.csv")
stopifnot(isTRUE(all.equal(jobs, expected, check.attributes = FALSE)))
# Write the protocol once, even when several array jobs start together.
path <- file.path(out, "protocol.rds")
if (!file.exists(path)) {
  tmp <- tempfile(tmpdir = out)
  saveRDS(protocol, tmp)
  if (!file.rename(tmp, path) && !file.exists(path)) stop("Cannot publish the protocol.")
}
if (!identical(protocol, readRDS(path))) stop("Protocol changed. Use a fresh extraction.")
message("Verified the 800 sample-size, association and repetition combinations.")
