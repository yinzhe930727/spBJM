## Fit spBJM for the risk comparison. modules/risk/load.R selects version 0.1.15.

r38_fit_controls <- list(
  random = "RIS",
  covariance = "UN",
  sharing = "shared",
  residual = "marker",
  df = 9L,
  n_int = 8L,
  lambda = c(intercept = 10, time = 10, baseline = 10),
  smoothing_scope = "marker",
  maxit = 320L,
  tol = 1e-4,
  hfs_maxit = 160L
)

r38_prepare <- function(simulation) {
  if (!exists("r63_standardize_baseline", mode = "function")) {
    stop(paste(
      "baseline_standardization.R must be sourced before",
      "prediction_package_workflow.R"
    ))
  }
  baseline <- r63_standardize_baseline(simulation$long)
  prepared <- splineBJM::sbjm_prepare(
    baseline$data,
    id = "subject_id",
    time = "time",
    event_time = "fup_time",
    event = "evt",
    marker = "oc",
    value = "y",
    markers = simulation$config$markers,
    baseline = ~ x1 + x2,
    standardize = TRUE
  )
  list(
    prepared = prepared,
    baseline_recipe = baseline$recipe,
    baseline_summary = baseline$summary
  )
}

r38_fit <- function(simulation, smoothing = c("hfs", "fixed"),
                    controls = r38_fit_controls) {
  smoothing <- match.arg(smoothing)
  preparation <- r38_prepare(simulation)
  prepared <- preparation$prepared
  elapsed <- system.time({
    model <- splineBJM::sbjm_fit(
      prepared,
      tau = simulation$config$tau,
      random = controls$random,
      covariance = controls$covariance,
      sharing = controls$sharing,
      covariance_time = "log-linear",
      residual = controls$residual,
      df = controls$df,
      n_int = controls$n_int,
      lambda = controls$lambda,
      smoothing = smoothing,
      smoothing_scope = controls$smoothing_scope,
      maxit = controls$maxit,
      tol = controls$tol,
      hfs_maxit = controls$hfs_maxit,
      verbose = FALSE
    )
  })
  list(
    model = model,
    prepared = prepared,
    elapsed = elapsed,
    covariance_time = "log-linear",
    smoothing = smoothing,
    baseline_recipe = preparation$baseline_recipe,
    baseline_summary = preparation$baseline_summary
  )
}

r38_fit_diagnostics <- function(model) {
  fit <- model$fit
  committed_cycle_iterations <- vapply(fit$loglik_path, nrow, integer(1))
  finite_parameters <- all(is.finite(c(
    fit$theta,
    unlist(fit$Omega, use.names = FALSE),
    fit$residual$variance
  )))
  trend_contract <- !is.null(fit$omega_trend) &&
    !is.null(fit$residual_trend) &&
    length(fit$omega_trend$slope) == length(model$data$markers) &&
    length(fit$residual_trend$slope) == length(model$data$markers)
  expected_lambda <- unlist(lapply(
    c("intercept", "time", "baseline"),
    function(role) paste(role, model$data$markers, sep = "::")
  ), use.names = FALSE)
  lambda_schema_valid <- identical(fit$smoothing_scope, "marker") &&
    identical(names(fit$lambda), expected_lambda) &&
    identical(dim(fit$lambda_by_marker),
              c(length(model$data$markers), 3L)) &&
    identical(rownames(fit$lambda_by_marker), model$data$markers) &&
    identical(colnames(fit$lambda_by_marker),
              c("intercept", "time", "baseline")) &&
    all(is.finite(fit$lambda_by_marker)) && all(fit$lambda_by_marker > 0)
  synchronized <- sum(committed_cycle_iterations) == fit$iterations
  base_safe <- isTRUE(fit$converged) && finite_parameters &&
    trend_contract && lambda_schema_valid && synchronized &&
    !isTRUE(fit$trend_boundary) &&
    !isTRUE(fit$solve_eigen_fallback) &&
    !isTRUE(fit$hfs_excessive_jitter) &&
    is.finite(fit$hfs_relative_jitter) && fit$hfs_relative_jitter <= 1e-6 &&
    is.finite(fit$solve_min_rcond) && fit$solve_min_rcond > 0
  status <- if (isTRUE(fit$qualified)) {
    if (identical(fit$hfs_stop_reason, "fixed_smoothing")) {
      "fixed_qualified"
    } else "qualified_stationary"
  } else if (base_safe && fit$hfs_stop_reason %in%
             c("outer_iteration_limit", "no_accepted_update")) {
    "retained_hfs_terminal"
  } else if (base_safe &&
             identical(fit$hfs_stop_reason, "candidate_fixed_cycle_failed")) {
    "diagnostic_candidate_rollback"
  } else "unusable"
  list(
    converged = isTRUE(fit$converged),
    lambda_converged = isTRUE(fit$lambda_converged),
    qualified = isTRUE(fit$qualified),
    analysis_status = status,
    usable_primary = status %in% c(
      "fixed_qualified", "qualified_stationary", "retained_hfs_terminal"
    ),
    trend_contract_valid = trend_contract,
    lambda_schema_valid = lambda_schema_valid,
    qualification_min_rcond = fit$qualification_min_rcond %||% NA_real_,
    rcond_cutoff_disabled = is.na(fit$qualification_min_rcond %||% NA_real_),
    hfs_stop_reason = fit$hfs_stop_reason,
    committed_iterations = fit$iterations,
    attempted_iterations = fit$attempted_iterations,
    committed_cycle_iterations = committed_cycle_iterations,
    synchronized_committed_iterations = synchronized,
    lambda_trace_rows = if (is.null(fit$lambda_trace)) 0L else
      nrow(fit$lambda_trace),
    hfs_updates = if (is.null(fit$lambda_trace)) 0L else
      length(unique(fit$lambda_trace$cycle)),
    trend_boundary = isTRUE(fit$trend_boundary),
    solve_eigen_fallback = isTRUE(fit$solve_eigen_fallback),
    solve_min_rcond = fit$solve_min_rcond,
    hfs_relative_jitter = fit$hfs_relative_jitter,
    hfs_excessive_jitter = isTRUE(fit$hfs_excessive_jitter),
    finite_parameters = finite_parameters,
    final_lambda = fit$lambda
  )
}
