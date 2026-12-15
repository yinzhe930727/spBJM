#!/usr/bin/env Rscript

args <- commandArgs(TRUE)
arg <- function(name, default = NULL) {
  prefix <- paste0("--", name, "=")
  hit <- args[startsWith(args, prefix)]
  if (length(hit)) substring(hit[[1L]], nchar(prefix) + 1L) else default
}
as_flag <- function(value) {
  value <- tolower(trimws(as.character(value)))
  if (!value %in% c("true", "false", "1", "0", "yes", "no")) {
    stop("invalid Boolean value: ", value, call. = FALSE)
  }
  value %in% c("true", "1", "yes")
}
sha256_file <- function(path) {
  line <- system2("sha256sum", path, stdout = TRUE, stderr = TRUE)
  if (!length(line)) stop("sha256sum failed for ", path, call. = FALSE)
  strsplit(line[[1L]], "[[:space:]]+")[[1L]][[1L]]
}
exact_interval <- function(successes, denominator) {
  if (!is.finite(denominator) || denominator < 1L) {
    return(c(NA_real_, NA_real_))
  }
  unname(stats::binom.test(successes, denominator)$conf.int)
}
parse_alphas <- function(value) {
  answer <- suppressWarnings(as.numeric(strsplit(as.character(value),
                                                 "|", fixed = TRUE)[[1L]]))
  if (!length(answer) || any(!is.finite(answer)) ||
      any(answer <= 0 | answer >= 1)) {
    stop("manifest contains an invalid alpha grid: ", value, call. = FALSE)
  }
  sort(unique(answer))
}

script_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
script <- normalizePath(sub("^--file=", "", script_arg[[1L]]),
                        mustWork = TRUE)
root <- normalizePath(arg("root", dirname(dirname(script))), mustWork = TRUE)
manifest_path <- normalizePath(arg("manifest"), mustWork = TRUE)
output_root <- normalizePath(arg("output-root"), mustWork = FALSE)
run_tag <- arg("run-tag", "parametric_full_grid")
summary_root <- normalizePath(
  arg("summary-root", file.path(output_root, run_tag, "summary")),
  mustWork = FALSE
)
allow_incomplete <- as_flag(arg("allow-incomplete", "false"))

if (!requireNamespace("data.table", quietly = TRUE)) {
  stop("Package 'data.table' is required for aggregation.", call. = FALSE)
}
DT <- data.table::as.data.table
manifest <- DT(utils::read.csv(
  manifest_path, stringsAsFactors = FALSE, check.names = FALSE
))
required <- c(
  "scenario_index", "scenario_id", "kind", "censoring", "requested_reps",
  "n", "grid_points", "random", "maxit", "dgp", "study_part",
  "B_parametric", "max_parametric_attempts", "alphas",
  "calibration_protocol_id", "source_manifest_sha256"
)
if (!all(required %in% names(manifest)) || anyDuplicated(manifest$scenario_id) ||
    any(manifest$requested_reps < 1L) ||
    !identical(manifest$scenario_index, seq_len(nrow(manifest)))) {
  stop("parametric-bootstrap manifest is malformed.", call. = FALSE)
}
if (any(tolower(as.character(manifest$grid_points)) != "full") ||
    any(manifest$B_parametric != 199L) ||
    any(manifest$max_parametric_attempts != 219L)) {
  stop("manifest is not the sealed full-grid B=199/219 design.",
       call. = FALSE)
}
manifest_sha256 <- sha256_file(manifest_path)
methods <- c("CCA", "Conditional expectation")
replication_root <- file.path(output_root, run_tag, "replications")

blank_method <- function(scenario, replication, issue, method,
                         artifact_present, identity_valid,
                         actual_censoring = NA_real_) {
  row <- data.frame(
    scenario_id = scenario$scenario_id[[1L]], replication = replication,
    method = method,
    analysis = if (method == "CCA") "event" else "full",
    valid = FALSE, actual_censoring = actual_censoring,
    subjects = NA_integer_, events = NA_integer_, observations = NA_integer_,
    statistic = NA_real_, mean_statistic = NA_real_,
    covariance_statistic = NA_real_, p_value = NA_real_,
    p_mc_lower = NA_real_, p_mc_upper = NA_real_, exceedances = NA_integer_,
    valid_draws = 0L, attempted_draws = 0L, failed_draws = 0L,
    refit_retried_draws = 0L, observed_fit_convergence = NA_integer_,
    observed_fit_qualified = FALSE, observed_fit_boundary = NA,
    observed_fit_standardized_score = NA_real_,
    observed_fit_information_rcond = NA_real_,
    observed_fit_random_effect_ratio = NA_real_, runtime_seconds = NA_real_,
    cohort_seed = NA_integer_, bootstrap_seed = NA_integer_,
    B_parametric = as.integer(scenario$B_parametric[[1L]]),
    max_parametric_attempts =
      as.integer(scenario$max_parametric_attempts[[1L]]),
    grid_points = "full", calibration = as.character(scenario$calibration),
    decision_rule = as.character(scenario$decision_rule), error = issue,
    artifact_present = artifact_present,
    artifact_identity_valid = identity_valid,
    stringsAsFactors = FALSE
  )
  for (name in setdiff(names(scenario), names(row))) {
    row[[name]] <- scenario[[name]][[1L]]
  }
  row
}

expected_artifacts <- sum(as.integer(manifest$requested_reps))
artifact_rows <- vector("list", expected_artifacts)
method_rows <- vector("list", 2L * expected_artifacts)
artifact_number <- 0L
method_number <- 0L
for (j in seq_len(nrow(manifest))) {
  scenario <- manifest[j]
  for (replication in seq_len(as.integer(scenario$requested_reps[[1L]]))) {
    artifact_number <- artifact_number + 1L
    path <- file.path(
      replication_root, scenario$scenario_id[[1L]],
      sprintf("rep_%06d.rds", replication)
    )
    present <- file.exists(path)
    read_error <- ""
    artifact <- if (present) tryCatch(
      readRDS(path),
      error = function(e) {
        read_error <<- conditionMessage(e)
        NULL
      }
    ) else NULL
    issue <- ""
    identity_valid <- FALSE
    if (!present) {
      issue <- "missing artifact"
    } else if (!is.list(artifact) || !is.list(artifact$identity)) {
      issue <- paste0("unreadable artifact: ", read_error)
    } else {
      expected_identity <- list(
        scenario_index = as.integer(scenario$scenario_index[[1L]]),
        scenario_id = as.character(scenario$scenario_id[[1L]]),
        replication = as.integer(replication),
        dgp = as.character(scenario$dgp[[1L]]),
        study_part = as.character(scenario$study_part[[1L]]),
        n = as.integer(scenario$n[[1L]]),
        B_parametric = 199L, max_parametric_attempts = 219L,
        grid_points = "full", random = as.character(scenario$random[[1L]]),
        maxit = as.integer(scenario$maxit[[1L]]),
        calibration_protocol_id =
          as.character(scenario$calibration_protocol_id[[1L]]),
        manifest_sha256 = manifest_sha256,
        source_manifest_sha256 =
          as.character(scenario$source_manifest_sha256[[1L]])
      )
      identity_valid <- all(vapply(names(expected_identity), function(name) {
        identical(artifact$identity[[name]], expected_identity[[name]])
      }, logical(1L)))
      if (!identity_valid) issue <- "artifact identity does not match manifest"
    }
    actual <- if (identity_valid &&
      is.finite(artifact$dataset_summary$actual_censoring)) {
      artifact$dataset_summary$actual_censoring
    } else NA_real_
    source_fingerprint <- ""
    if (identity_valid && length(artifact$identity$source_md5)) {
      source_fingerprint <- paste(
        paste(names(artifact$identity$source_md5),
              unname(artifact$identity$source_md5), sep = "="),
        collapse = "|"
      )
    }
    artifact_rows[[artifact_number]] <- data.table::data.table(
      scenario_index = as.integer(scenario$scenario_index[[1L]]),
      scenario_id = scenario$scenario_id[[1L]], replication = replication,
      path = path, artifact_present = present,
      artifact_identity_valid = identity_valid,
      actual_censoring = actual, source_fingerprint = source_fingerprint,
      issue = issue
    )
    if (identity_valid && is.data.frame(artifact$results)) {
      values <- artifact$results
      for (method in methods) {
        method_number <- method_number + 1L
        row <- values[values$method == method, , drop = FALSE]
        if (nrow(row) != 1L) {
          method_rows[[method_number]] <- blank_method(
            scenario, replication,
            "artifact does not contain exactly one method row", method,
            TRUE, TRUE, actual
          )
        } else {
          row$artifact_present <- TRUE
          row$artifact_identity_valid <- TRUE
          row$valid <- isTRUE(row$valid[[1L]]) &&
            is.finite(row$statistic[[1L]]) && is.finite(row$p_value[[1L]]) &&
            identical(as.integer(row$valid_draws[[1L]]), 199L) &&
            is.finite(row$attempted_draws[[1L]]) &&
            row$attempted_draws[[1L]] >= 199L &&
            row$attempted_draws[[1L]] <= 219L
          if (!row$valid && !nzchar(row$error[[1L]])) {
            row$error <- "invalid statistic, p-value, or bootstrap draw count"
          }
          for (name in setdiff(names(scenario), names(row))) {
            row[[name]] <- scenario[[name]][[1L]]
          }
          method_rows[[method_number]] <- row
        }
      }
    } else {
      for (method in methods) {
        method_number <- method_number + 1L
        method_rows[[method_number]] <- blank_method(
          scenario, replication, issue, method, present, identity_valid, actual
        )
      }
    }
  }
}
artifacts <- data.table::rbindlist(artifact_rows, fill = TRUE)
results <- data.table::rbindlist(method_rows, fill = TRUE)
data.table::setorder(results, scenario_index, replication, method)

group_columns <- intersect(
  c("scenario_index", "scenario_id", "study_part", "kind", "stage",
    "censoring", "censor_target", "mechanism", "level", "n",
    "alternative", "theta", "method"), names(results)
)
summarize_rejections <- function(x) {
  alphas <- parse_alphas(unique(x$alphas)[[1L]])
  data.table::rbindlist(lapply(alphas, function(alpha) {
    valid <- x$valid & is.finite(x$p_value)
    rejected <- valid & x$p_value <= alpha
    valid_n <- sum(valid)
    requested <- nrow(x)
    successes <- sum(rejected)
    rate_valid <- if (valid_n) successes / valid_n else NA_real_
    rate_fixed <- successes / requested
    ci_valid <- exact_interval(successes, valid_n)
    ci_fixed <- exact_interval(successes, requested)
    ci_fit <- exact_interval(valid_n, requested)
    censor <- x$actual_censoring[
      x$artifact_identity_valid & is.finite(x$actual_censoring)
    ]
    runtime <- x$runtime_seconds[valid & is.finite(x$runtime_seconds)]
    data.table::data.table(
      alpha = alpha, decision_rule = "p <= alpha",
      requested = requested, artifacts_present = sum(x$artifact_present),
      identity_valid = sum(x$artifact_identity_valid), valid_fits = valid_n,
      failures_or_missing = requested - valid_n,
      valid_fit_rate = valid_n / requested,
      valid_fit_ci_low = ci_fit[[1L]], valid_fit_ci_high = ci_fit[[2L]],
      rejections = successes, rejection_rate_valid = rate_valid,
      mcse_valid = if (valid_n)
        sqrt(rate_valid * (1 - rate_valid) / valid_n) else NA_real_,
      ci_valid_low = ci_valid[[1L]], ci_valid_high = ci_valid[[2L]],
      rejection_rate_fixed_denominator = rate_fixed,
      mcse_fixed_denominator =
        sqrt(rate_fixed * (1 - rate_fixed) / requested),
      ci_fixed_low = ci_fixed[[1L]], ci_fixed_high = ci_fixed[[2L]],
      actual_censoring_mean = if (length(censor)) mean(censor) else NA_real_,
      actual_censoring_mcse = if (length(censor) > 1L)
        stats::sd(censor) / sqrt(length(censor)) else NA_real_,
      actual_censoring_min = if (length(censor)) min(censor) else NA_real_,
      actual_censoring_max = if (length(censor)) max(censor) else NA_real_,
      bootstrap_attempts = sum(x$attempted_draws[valid], na.rm = TRUE),
      bootstrap_failed_attempts = sum(x$failed_draws[valid], na.rm = TRUE),
      outer_replicates_with_retry = sum(
        valid & is.finite(x$refit_retried_draws) &
          x$refit_retried_draws > 0L
      ),
      median_runtime_seconds = if (length(runtime))
        stats::median(runtime) else NA_real_,
      total_runtime_seconds = if (length(runtime)) sum(runtime) else NA_real_
    )
  }))
}
rejection_summary <- results[, summarize_rejections(.SD), by = group_columns]
size_summary <- rejection_summary[kind == "size"]
power_summary <- rejection_summary[kind == "power"]

paired_rows <- list()
paired_number <- 0L
for (scenario_key in unique(results$scenario_id)) {
  x <- results[results$scenario_id == scenario_key]
  cca <- x[method == "CCA"]
  ce <- x[method == "Conditional expectation"]
  paired <- merge(
    cca[, .(replication, valid_cca = valid, p_cca = p_value)],
    ce[, .(replication, valid_ce = valid, p_ce = p_value)],
    by = "replication", all = TRUE
  )
  alphas <- parse_alphas(unique(x$alphas)[[1L]])
  metadata <- x[1L, setdiff(group_columns, "method"), with = FALSE]
  for (alpha in alphas) {
    paired_number <- paired_number + 1L
    valid <- paired$valid_cca & paired$valid_ce &
      is.finite(paired$p_cca) & is.finite(paired$p_ce)
    cca_reject <- paired$p_cca[valid] <= alpha
    ce_reject <- paired$p_ce[valid] <= alpha
    difference <- as.integer(ce_reject) - as.integer(cca_reject)
    valid_n <- length(difference)
    estimate <- if (valid_n) mean(difference) else NA_real_
    mcse <- if (valid_n > 1L) stats::sd(difference) / sqrt(valid_n) else NA_real_
    value <- data.table::data.table(
      alpha = alpha, decision_rule = "p <= alpha",
      requested_pairs = nrow(paired), valid_pairs = valid_n,
      failures_or_missing_pairs = nrow(paired) - valid_n,
      cca_rejections = sum(cca_reject), ce_rejections = sum(ce_reject),
      ce_only_rejections = sum(ce_reject & !cca_reject),
      cca_only_rejections = sum(cca_reject & !ce_reject),
      both_reject = sum(cca_reject & ce_reject),
      neither_reject = sum(!cca_reject & !ce_reject),
      ce_minus_cca = estimate, paired_mcse = mcse,
      ci_low = if (is.finite(mcse)) max(-1, estimate - 1.96 * mcse)
        else NA_real_,
      ci_high = if (is.finite(mcse)) min(1, estimate + 1.96 * mcse)
        else NA_real_
    )
    paired_rows[[paired_number]] <- cbind(metadata, value)
  }
}
paired_summary <- data.table::rbindlist(paired_rows, fill = TRUE)
paired_power_summary <- paired_summary[kind == "power"]

failure_summary <- results[, .(
  requested = .N, artifacts_present = sum(artifact_present),
  identity_valid = sum(artifact_identity_valid), valid_fits = sum(valid),
  failures_or_missing = sum(!valid), failure_rate = mean(!valid),
  total_bootstrap_failed_attempts = sum(failed_draws, na.rm = TRUE),
  outer_replicates_with_retry = sum(
    is.finite(refit_retried_draws) & refit_retried_draws > 0L
  ),
  error_modes = paste(sort(unique(error[!valid & nzchar(error)])),
                      collapse = " | ")
), by = group_columns]

dir.create(summary_root, recursive = TRUE, showWarnings = FALSE)
data.table::fwrite(manifest, file.path(summary_root, "sealed_manifest.csv"))
data.table::fwrite(artifacts,
                   file.path(summary_root, "artifact_inventory.csv"))
data.table::fwrite(results,
                   file.path(summary_root, "replication_results.csv"))
data.table::fwrite(rejection_summary,
                   file.path(summary_root, "rejection_summary.csv"))
data.table::fwrite(size_summary, file.path(summary_root, "size_summary.csv"))
data.table::fwrite(power_summary, file.path(summary_root, "power_summary.csv"))
data.table::fwrite(paired_summary,
                   file.path(summary_root, "paired_method_summary.csv"))
data.table::fwrite(paired_power_summary,
                   file.path(summary_root, "paired_power_summary.csv"))
data.table::fwrite(failure_summary,
                   file.path(summary_root, "failure_summary.csv"))

valid_artifacts <- artifacts$artifact_identity_valid
distinct_fingerprints <- data.table::uniqueN(
  artifacts$source_fingerprint[valid_artifacts &
                                 nzchar(artifacts$source_fingerprint)]
)
run_status <- data.table::data.table(
  run_tag = run_tag, manifest = manifest_path,
  manifest_sha256 = manifest_sha256,
  expected_artifacts = expected_artifacts,
  artifacts_present = sum(artifacts$artifact_present),
  identity_valid_artifacts = sum(valid_artifacts),
  missing_or_invalid_artifacts = sum(!valid_artifacts),
  expected_method_results = 2L * expected_artifacts,
  valid_method_results = sum(results$valid),
  invalid_method_results = sum(!results$valid),
  distinct_source_fingerprints = distinct_fingerprints,
  complete = all(valid_artifacts) && distinct_fingerprints == 1L,
  generated_at_utc = format(Sys.time(), tz = "UTC", usetz = TRUE)
)
data.table::fwrite(run_status, file.path(summary_root, "run_status.csv"))
print(run_status)
if (!allow_incomplete && !run_status$complete[[1L]]) {
  stop(
    "aggregation is incomplete; fixed-denominator summaries were retained. ",
    "Use --allow-incomplete=true only for pilot or audit output.",
    call. = FALSE
  )
}
