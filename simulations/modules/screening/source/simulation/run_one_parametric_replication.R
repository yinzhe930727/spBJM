#!/usr/bin/env Rscript
source("scripts/common.R")


args <- commandArgs(TRUE)
`%||%` <- function(x, y) if (is.null(x)) y else x
arg <- function(name, default = NULL) {
  prefix <- paste0("--", name, "=")
  hit <- args[startsWith(args, prefix)]
  if (length(hit)) substring(hit[[1L]], nchar(prefix) + 1L) else default
}
as_integer <- function(value, label, minimum = 1L) {
  answer <- suppressWarnings(as.integer(value))
  if (length(answer) != 1L || is.na(answer) || answer < minimum) {
    stop(label, " must be an integer >= ", minimum, ".", call. = FALSE)
  }
  answer
}
sha256_file <- function(path) digest::digest(file=path,algo='sha256')

script_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
script <- normalizePath(sub("^--file=", "", script_arg[[1L]]), mustWork = TRUE)
root <- normalizePath(arg("root", dirname(dirname(script))), mustWork = TRUE)
manifest_path <- normalizePath(arg("manifest"), mustWork = TRUE)
manifest <- utils::read.csv(
  manifest_path, stringsAsFactors = FALSE, check.names = FALSE
)
required <- c(
  "scenario_index", "scenario_id", "kind", "censoring", "requested_reps",
  "n", "grid_points", "random", "maxit", "dgp", "study_part",
  "B_parametric", "max_parametric_attempts", "alphas", "calibration",
  "calibration_protocol_id", "decision_rule", "source_manifest_sha256"
)
if (!all(required %in% names(manifest)) || anyDuplicated(manifest$scenario_id) ||
    any(manifest$requested_reps < 1L) ||
    !identical(manifest$scenario_index, seq_len(nrow(manifest)))) {
  stop("parametric-bootstrap manifest is malformed.", call. = FALSE)
}

task_index_text <- arg("task-index")
scenario_index_text <- arg("scenario-index")
replication_text <- arg("replication")
if (!is.null(task_index_text)) {
  if (!is.null(scenario_index_text) || !is.null(replication_text)) {
    stop("use --task-index or the scenario/replication pair, not both.",
         call. = FALSE)
  }
  task_index <- as_integer(task_index_text, "task-index")
  cumulative <- cumsum(as.integer(manifest$requested_reps))
  if (task_index > tail(cumulative, 1L)) {
    stop("task-index exceeds the fixed manifest denominator.", call. = FALSE)
  }
  scenario_index <- which(task_index <= cumulative)[[1L]]
  previous <- if (scenario_index == 1L) 0L else cumulative[scenario_index - 1L]
  replication <- task_index - previous
} else {
  scenario_index <- as_integer(scenario_index_text %||% "1", "scenario-index")
  replication <- as_integer(replication_text %||% "1", "replication")
  if (scenario_index > nrow(manifest) ||
      replication > manifest$requested_reps[scenario_index]) {
    stop("scenario-index/replication is outside the manifest.", call. = FALSE)
  }
  task_index <- sum(manifest$requested_reps[seq_len(scenario_index - 1L)]) +
    replication
}
scenario <- manifest[scenario_index, , drop = FALSE]

source(file.path(root, "R", "load.R"), local = FALSE)
bjm_screen_source(root, envir = .GlobalEnv)
source(file.path(root, "R", "raw_event_time_dgp.R"), local = FALSE)

if (!scenario$dgp[[1L]] %in% c("raw_event_time", "r61")) {
  stop("dgp must be raw_event_time or r61.", call. = FALSE)
}
if (scenario$dgp[[1L]] == "raw_event_time") {
  if (!identical(scenario$protocol_id[[1L]],
                 bjm_screen_raw_event_time_protocol$id) ||
      !identical(scenario$base_protocol_id[[1L]],
                 bjm_screen_r61_protocol$id)) {
    stop("raw-event-time protocol does not match the loaded DGP.",
         call. = FALSE)
  }
} else if (!identical(scenario$protocol_id[[1L]],
                      bjm_screen_r61_protocol$id)) {
  stop("R61 protocol does not match the loaded DGP.", call. = FALSE)
}

n <- as_integer(arg("n", scenario$n[[1L]]), "n", 20L)
B <- as_integer(arg("B-parametric", scenario$B_parametric[[1L]]),
                "B-parametric", 1L)
max_attempts <- as_integer(
  arg("max-parametric-attempts", scenario$max_parametric_attempts[[1L]]),
  "max-parametric-attempts", B
)
if (B != 199L || max_attempts != 219L ||
    !identical(tolower(as.character(scenario$grid_points[[1L]])), "full")) {
  stop("production requires B=199, max_attempts=219, and the full grid.",
       call. = FALSE)
}
maxit <- as_integer(arg("maxit", scenario$maxit[[1L]]), "maxit", 1L)
random <- toupper(arg("random", scenario$random[[1L]]))
if (!random %in% c("RI", "RIS")) stop("random must be RI or RIS.", call. = FALSE)
run_tag <- arg("run-tag", "parametric_full_grid")
if (!grepl("^[A-Za-z0-9_.-]+$", run_tag)) {
  stop("run-tag contains an unsafe character.", call. = FALSE)
}
output_root <- normalizePath(
  arg("output-root", file.path(root, "output")), mustWork = FALSE
)

source_files <- c(
  file.path(root, "R", c(
    "load.R", "survival_working_model.R", "prepare.R", "constancy_test.R",
    "r61_dgp.R", "raw_event_time_dgp.R", "parametric_bootstrap.R"
  )),
  manifest_path, script
)
source_files <- source_files[file.exists(source_files)]
source_md5 <- unname(tools::md5sum(source_files))
inside_root <- startsWith(source_files, paste0(root, .Platform$file.sep))
source_labels <- source_files
source_labels[inside_root] <- substring(
  source_files[inside_root], nchar(root) + 2L
)
names(source_md5) <- source_labels

# The seed deliberately omits censoring mechanism, effect mechanism, and
# analysis so matched scenarios and CCA/CE use paired Gaussian random streams.
bootstrap_seed <- .bjm_screen_hash_seed(
  bjm_screen_r61_protocol$id, bjm_screen_r61_protocol$master_seed,
  n, replication, "Gaussian full-refit parametric bootstrap"
)
identity <- list(
  schema = 2L, task_index = as.integer(task_index),
  scenario_index = as.integer(scenario$scenario_index[[1L]]),
  scenario_id = scenario$scenario_id[[1L]], replication = replication,
  dgp = scenario$dgp[[1L]], study_part = scenario$study_part[[1L]],
  n = n, B_parametric = B, max_parametric_attempts = max_attempts,
  grid_points = "full", random = random, maxit = maxit,
  calibration_protocol_id = scenario$calibration_protocol_id[[1L]],
  manifest_sha256 = sha256_file(manifest_path),
  source_manifest_sha256 = scenario$source_manifest_sha256[[1L]],
  source_md5 = source_md5, bootstrap_seed = bootstrap_seed
)
destination <- file.path(
  output_root, run_tag, "replications", scenario$scenario_id[[1L]],
  sprintf("rep_%06d.rds", replication)
)
if (file.exists(destination)) {
  previous <- tryCatch(readRDS(destination), error = function(e) NULL)
  if (is.list(previous) && identical(previous$identity, identity)) {
    message("Already complete with matching identity: ", destination)
    quit(save = "no", status = 0L)
  }
  stop("existing artifact has a different or unreadable identity: ",
       destination, call. = FALSE)
}

if (scenario$dgp[[1L]] == "raw_event_time") {
  coefficient_names <- c("nu0", "nu1", "gamma", "delta")
  coefficients <- as.numeric(scenario[1L, coefficient_names])
  names(coefficients) <- coefficient_names
  dataset <- bjm_screen_raw_event_time_generate(
    n = n, replication = replication,
    nu0 = coefficients[["nu0"]], nu1 = coefficients[["nu1"]],
    gamma = coefficients[["gamma"]], delta = coefficients[["delta"]],
    censoring = scenario$censoring[[1L]]
  )
} else {
  dataset <- bjm_screen_r61_generate(
    n = n, replication = replication,
    alternative = scenario$alternative[[1L]], theta = scenario$theta[[1L]],
    censoring = scenario$censoring[[1L]]
  )
}

bootstrap_audit <- list()
analyze <- function(analysis) {
  started <- proc.time()[["elapsed"]]
  method <- if (analysis == "event") "CCA" else "Conditional expectation"
  tryCatch({
    comparison <- bjm_screen_compare_calibrations(
      dataset$prepared, analysis = analysis,
      B_rademacher = 0L, B_parametric = B,
      rademacher_seed = bootstrap_seed, bootstrap_seed = bootstrap_seed,
      random = random, maxit = maxit, grid_points = NULL,
      restandardize = TRUE,
      max_attempts_parametric = max_attempts
    )
    overall <- comparison$parametric$summary[
      comparison$parametric$summary$component == "statistic", , drop = FALSE
    ]
    exceptional <- comparison$parametric$attempts[
      !comparison$parametric$attempts$valid |
        comparison$parametric$attempts$retried, , drop = FALSE
    ]
    bootstrap_audit[[analysis]] <<- list(
      summary = comparison$parametric$summary,
      exceptional_attempts = exceptional,
      all_valid = comparison$parametric$all_valid,
      timing = comparison$timing,
      observed_fit = c(
        convergence = comparison$null$convergence,
        qualified = comparison$null$qualified,
        at_boundary = comparison$null$at_boundary,
        standardized_score = comparison$null$standardized_score,
        information_rcond = comparison$null$information_rcond,
        random_effect_ratio = comparison$null$random_effect_ratio
      )
    )
    valid <- isTRUE(comparison$parametric$all_valid) &&
      nrow(overall) == 1L &&
      all(is.finite(c(comparison$observed, overall$p_value)))
    data.frame(
      method = method, analysis = analysis, valid = valid,
      subjects = comparison$design$subjects,
      events = comparison$design$events,
      observations = comparison$design$observations,
      statistic = unname(comparison$observed[["statistic"]]),
      mean_statistic = unname(comparison$observed[["mean"]]),
      covariance_statistic = unname(comparison$observed[["covariance"]]),
      p_value = overall$p_value,
      p_mc_lower = overall$p_mc_lower, p_mc_upper = overall$p_mc_upper,
      exceedances = overall$exceedances,
      valid_draws = overall$valid_draws,
      attempted_draws = overall$attempted_draws,
      failed_draws = overall$failed_draws,
      refit_retried_draws = overall$retried_draws,
      observed_fit_convergence = comparison$null$convergence,
      observed_fit_qualified = comparison$null$qualified,
      observed_fit_boundary = comparison$null$at_boundary,
      observed_fit_standardized_score = comparison$null$standardized_score,
      observed_fit_information_rcond = comparison$null$information_rcond,
      observed_fit_random_effect_ratio = comparison$null$random_effect_ratio,
      runtime_seconds = proc.time()[["elapsed"]] - started,
      error = if (valid) "" else
        "fewer than 199 valid bootstrap draws in 219 attempts",
      stringsAsFactors = FALSE
    )
  }, error = function(e) {
    bootstrap_audit[[analysis]] <<- list(error = conditionMessage(e))
    data.frame(
      method = method, analysis = analysis, valid = FALSE,
      subjects = if (analysis == "event") sum(dataset$subject$Delta) else n,
      events = sum(dataset$subject$Delta), observations = NA_integer_,
      statistic = NA_real_, mean_statistic = NA_real_,
      covariance_statistic = NA_real_, p_value = NA_real_,
      p_mc_lower = NA_real_, p_mc_upper = NA_real_,
      exceedances = NA_integer_, valid_draws = 0L,
      attempted_draws = 0L, failed_draws = 0L,
      refit_retried_draws = 0L,
      observed_fit_convergence = NA_integer_,
      observed_fit_qualified = FALSE, observed_fit_boundary = NA,
      observed_fit_standardized_score = NA_real_,
      observed_fit_information_rcond = NA_real_,
      observed_fit_random_effect_ratio = NA_real_,
      runtime_seconds = proc.time()[["elapsed"]] - started,
      error = conditionMessage(e), stringsAsFactors = FALSE
    )
  })
}
results <- do.call(rbind, lapply(c("event", "full"), analyze))
results$scenario_id <- scenario$scenario_id[[1L]]
results$replication <- replication
results$actual_censoring <- dataset$actual_censoring
results$cohort_seed <- dataset$config$cohort_seed
results$bootstrap_seed <- bootstrap_seed
results$B_parametric <- B
results$max_parametric_attempts <- max_attempts
results$grid_points <- "full"
results$calibration <- scenario$calibration[[1L]]
results$decision_rule <- scenario$decision_rule[[1L]]
results <- results[, c(
  "scenario_id", "replication", "method", "analysis", "valid",
  "actual_censoring", "subjects", "events", "observations", "statistic",
  "mean_statistic", "covariance_statistic", "p_value", "p_mc_lower",
  "p_mc_upper", "exceedances", "valid_draws", "attempted_draws",
  "failed_draws", "refit_retried_draws", "observed_fit_convergence",
  "observed_fit_qualified", "observed_fit_boundary",
  "observed_fit_standardized_score", "observed_fit_information_rcond",
  "observed_fit_random_effect_ratio", "runtime_seconds", "cohort_seed",
  "bootstrap_seed", "B_parametric", "max_parametric_attempts",
  "grid_points", "calibration", "decision_rule", "error"
)]

artifact <- list(
  identity = identity, scenario = scenario,
  dataset_summary = list(
    actual_censoring = dataset$actual_censoring,
    events = sum(dataset$subject$Delta), visits = nrow(dataset$long),
    tilde_T_range = range(dataset$subject$tilde_T),
    T_range = range(dataset$subject$T), Y_range = range(dataset$long$Y)
  ),
  results = results, bootstrap_audit = bootstrap_audit,
  session = utils::sessionInfo()
)
dir.create(dirname(destination), recursive = TRUE, showWarnings = FALSE)
temporary <- tempfile("replication_", tmpdir = dirname(destination),
                      fileext = ".rds")
on.exit(unlink(temporary), add = TRUE)
artifact$software <- fit_environment()
saveRDS(artifact, temporary, version = 3L)
if (!file.rename(temporary, destination)) {
  stop("atomic artifact rename failed: ", destination, call. = FALSE)
}
message("Wrote ", destination)
print(results[, c(
  "method", "valid", "actual_censoring", "statistic", "p_value",
  "valid_draws", "attempted_draws", "runtime_seconds", "error"
)], row.names = FALSE)
