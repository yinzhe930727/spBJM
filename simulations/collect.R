# Every scheduled job needs a file. A recorded fit failure counts as an
# attempted job. Missing files stop collection. Figure 1 also needs a density
# from each fit, so its diagnostics are written before checking for missing curves.
source("scripts/common.R")
library(data.table)
setDTthreads(1L)
args <- commandArgs(trailingOnly = TRUE)
studies <- c("risk", "future", "screening")
if (length(args) != 1 || !args[1] %in% c(studies, "all")) {
  stop("Use Rscript collect.R {risk|future|screening|all}")
}
destination <- "results/collected"
dir.create(destination, recursive = TRUE, showWarnings = FALSE)

require_files <- function(paths) {
  missing <- paths[!file.exists(paths)]
  if (length(missing)) {
    stop(length(missing), " of ", length(paths), " jobs missing. First missing file: ",
      missing[1], ". Resume with refit.R before collecting.",
      call. = FALSE
    )
  }
}

collect_risk <- function(folder) {
  jobs <- expand.grid(
    method = c("landmark_cox", "splineBJM", "SLBJM", "JMbayes2"),
    repetition = 1:100, M = c(1L, 5L), stringsAsFactors = FALSE
  )
  files <- with(jobs, sprintf("results/risk/fits/K%d_rep%03d_%s.rds", M, repetition, method))
  require_files(files)
  records <- vector("list", nrow(jobs))
  estimates <- vector("list", nrow(jobs))
  for (i in seq_along(files)) {
    z <- readRDS(files[i])
    fit <- z$method
    stopifnot(
      z$K == jobs$M[i], z$replication == jobs$repetition[i],
      z$method_key == jobs$method[i]
    )
    # The published slBJM rule accepts usable fixed-budget predictions even
    # without convergence. The other methods use their qualification flags.
    keep <- if (z$method_key == "SLBJM") isTRUE(fit$usable_prediction) else isTRUE(fit$qualified)
    records[[i]] <- data.table(
      K = z$K, replication = z$replication, method = z$method_key,
      primary_eligible = keep, status = fit$status
    )
    if (!keep) next
    metrics <- as.data.table(fit$external_tdroc)
    stopifnot(nrow(metrics) == 6, all(is.finite(c(metrics$AUC, metrics$BS))))
    values <- melt(metrics,
      id.vars = c("landmark", "horizon"),
      measure.vars = c("AUC", "BS"), variable.name = "metric"
    )
    estimates[[i]] <- cbind(records[[i]], values, backend = "tdROC")
  }
  fwrite(rbindlist(records), file.path(folder, "prediction_records.csv"))
  fwrite(rbindlist(estimates), file.path(folder, "prediction_metrics.csv"))
}

collect_future <- function(folder) {
  protocol <- readRDS("modules/future/protocol.rds")
  jobs <- protocol$jobs
  stopifnot(nrow(jobs) == 800)
  files <- file.path("modules/future/results/replicates", paste0(jobs$job_id, ".rds"))
  require_files(files)
  diagnostics <- curves <- vector("list", nrow(jobs))
  for (i in seq_along(files)) {
    z <- readRDS(files[i])
    d <- z$diagnostics
    stopifnot(
      identical(z$protocol_config, protocol$config), d$seed == jobs$seed[i],
      d$a == jobs$a[i], d$n == jobs$n[i], d$replicate == jobs$replicate[i]
    )
    diagnostics[[i]] <- as.data.table(d)
    # Figure 1 includes every returned fit, even when a diagnostic flag is false.
    if (is.null(z$curves)) next
    curve <- z$curves[[which(protocol$config$future == 6)]]
    stopifnot(curve$t == 6, length(curve$density) == length(protocol$config$y_grid))
    curves[[i]] <- data.table(
      a = d$a, n = d$n, replicate = d$replicate,
      y = protocol$config$y_grid, density = curve$density
    )
  }
  fwrite(rbindlist(diagnostics, fill = TRUE), file.path(folder, "diagnostics.csv"))
  if (any(vapply(curves, is.null, logical(1)))) {
    stop("Missing fitted curves. Inspect diagnostics.csv before plotting Figure 1.")
  }
  fwrite(rbindlist(curves), file.path(folder, "fitted_densities.csv.gz"), compress = "gzip")
}

collect_screening <- function(folder) {
  for (kind in c("null", "power")) {
    manifest <- fread(paste0("modules/screening/", kind, "_manifest.csv"))
    reps <- if (kind == "null") 2001:2500 else 1:500
    files <- unlist(lapply(manifest$scenario_id, function(id) {
      file.path("results/screening", kind, "replications", id, sprintf("rep_%06d.rds", reps))
    }))
    require_files(files)
    tests <- rbindlist(lapply(files, function(path) readRDS(path)$results), fill = TRUE)
    data <- tests[analysis == "full", .(
      scenario_id, replication, analysis, valid,
      p_value, valid_draws, B_parametric, cohort_seed, bootstrap_seed
    )]
    stopifnot(nrow(data) == length(files))
    fwrite(data, file.path(folder, paste0(kind, "_replications.csv.gz")), compress = "gzip")
  }
}

for (study in if (args[1] == "all") studies else args[1]) {
  folder <- file.path(destination, study)
  dir.create(folder, recursive = TRUE, showWarnings = FALSE)
  message("Checking and collecting ", study, " jobs")
  switch(study,
    risk = collect_risk(folder),
    future = collect_future(folder),
    screening = collect_screening(folder)
  )
}
