## Fit a method and score its predictions on one simulated test cohort.

r38_method_failure <- function(method, stage, condition, elapsed = NA_real_) {
  list(
    method = method,
    completed = FALSE,
    qualified = FALSE,
    status = paste0(stage, "_error"),
    failure_reason = conditionMessage(condition),
    elapsed_seconds = elapsed,
    predictions = NULL,
    external_ipcw = NULL,
    external_tdroc = NULL
  )
}

r38_metrics_finite <- function(ipcw, tdroc) {
  !is.null(ipcw) && !is.null(tdroc) &&
    all(is.finite(c(ipcw$AUC, ipcw$BS, tdroc$AUC, tdroc$BS)))
}

r38_run_spline_prediction <- function(train, test) {
  started <- unname(proc.time()[["elapsed"]])
  tryCatch({
    run <- r38_fit(train, smoothing = "hfs")
    diagnostic <- r38_fit_diagnostics(run$model)
    bundle <- r38_spline_prediction_bundle(run, test)
    validity <- r38_prediction_validity(bundle$predictions, test)
    external_tdroc <- r38_evaluate_external_tdroc(bundle$predictions)
    finite_metrics <- r38_metrics_finite(bundle$external_ipcw, external_tdroc)
    baseline_preprocessing_safe <-
      run$baseline_recipe$training_post_mean_error <= 1e-12 &&
      run$baseline_recipe$training_post_sd_error <= 1e-12 &&
      identical(run$baseline_recipe$event_time_transformed, FALSE) &&
      identical(
        bundle$baseline_prediction_recipe,
        run$baseline_recipe
      ) &&
      identical(
        bundle$baseline_prediction_summary$event_time_transformed,
        FALSE
      )
    qualified <- isTRUE(diagnostic$usable_primary) &&
      isTRUE(validity$valid) && finite_metrics &&
      baseline_preprocessing_safe &&
      is.finite(bundle$external_ipcw_parity_error) &&
      bundle$external_ipcw_parity_error <= 1e-12
    failures <- c(
      if (!isTRUE(diagnostic$usable_primary)) {
        paste0("spline_fit_", diagnostic$analysis_status)
      },
      if (!isTRUE(validity$valid)) {
        paste0("prediction_invalid:", validity$error)
      },
      if (!finite_metrics) "nonfinite_metrics",
      if (!baseline_preprocessing_safe) "baseline_preprocessing_invalid",
      if (!is.finite(bundle$external_ipcw_parity_error) ||
          bundle$external_ipcw_parity_error > 1e-12) {
        "external_native_ipcw_parity"
      }
    )
    list(
      method = "splineBJM",
      completed = TRUE,
      qualified = qualified,
      status = if (qualified) "qualified" else "nonqualified",
      failure_reason = paste(failures, collapse = ";"),
      elapsed_seconds = unname(proc.time()[["elapsed"]]) - started,
      fit_elapsed_seconds = unname(run$elapsed[["elapsed"]]),
      fit_diagnostics = diagnostic,
      fit_summary = list(
        class = class(run$model),
        specification = run$model$specification,
        final_lambda = diagnostic$final_lambda,
        marker_center = run$prepared$recipe$marker_center,
        marker_scale = run$prepared$recipe$marker_scale,
        baseline_center = run$baseline_recipe$center,
        baseline_scale = run$baseline_recipe$scale,
        baseline_training_post_mean_error =
          run$baseline_recipe$training_post_mean_error,
        baseline_training_post_sd_error =
          run$baseline_recipe$training_post_sd_error,
        prediction_baseline_summary =
          bundle$baseline_prediction_summary
      ),
      predictions = bundle$predictions,
      prediction_validity = validity,
      baseline_preprocessing_safe = baseline_preprocessing_safe,
      external_ipcw = bundle$external_ipcw,
      external_tdroc = external_tdroc,
      native_ipcw = bundle$native_ipcw,
      native_tdroc = bundle$native_tdroc,
      external_native_ipcw_parity_error =
        bundle$external_ipcw_parity_error
    )
  }, error = function(condition) {
    r38_method_failure(
      "splineBJM", "fit_or_prediction", condition,
      unname(proc.time()[["elapsed"]]) - started
    )
  })
}

r38_run_landmark_prediction <- function(train, test) {
  started <- unname(proc.time()[["elapsed"]])
  tryCatch({
    bundle <- r38_landmark_predictions(train, test, return_bundle = TRUE)
    validity <- r38_prediction_validity(bundle$predictions, test)
    ipcw <- r38_evaluate_external_ipcw(bundle$predictions)
    tdroc <- r38_evaluate_external_tdroc(bundle$predictions)
    finite_metrics <- r38_metrics_finite(ipcw, tdroc)
    qualified <- isTRUE(validity$valid) && finite_metrics
    failures <- c(
      if (!isTRUE(validity$valid)) {
        paste0("prediction_invalid:", validity$error)
      },
      if (!finite_metrics) "nonfinite_metrics"
    )
    list(
      method = "landmark_cox",
      completed = TRUE,
      qualified = qualified,
      status = if (qualified) "qualified" else "nonqualified",
      failure_reason = paste(failures, collapse = ";"),
      elapsed_seconds = unname(proc.time()[["elapsed"]]) - started,
      fit_elapsed_by_landmark = bundle$elapsed_by_landmark,
      fit_summary = lapply(bundle$fits, function(value) list(
        coefficients = stats::coef(value),
        loglik = as.numeric(stats::logLik(value)),
        n = stats::nobs(value)
      )),
      predictions = bundle$predictions,
      prediction_validity = validity,
      external_ipcw = ipcw,
      external_tdroc = tdroc
    )
  }, error = function(condition) {
    r38_method_failure(
      "landmark_cox", "fit_or_prediction", condition,
      unname(proc.time()[["elapsed"]]) - started
    )
  })
}

r38_run_jmbayes2_prediction <- function(train, test, truth_label,
                                        replication) {
  started <- unname(proc.time()[["elapsed"]])
  fit_control <- modifyList(
    r38_jmbayes2_production_control,
    list(seed = r38_jmbayes2_seed(truth_label, replication, "fit"))
  )
  prediction_seed <- r38_jmbayes2_seed(
    truth_label, replication, "prediction"
  )
  tryCatch({
    bundle <- r38_jmbayes2_fit(train, control = fit_control)
    diagnostic <- tryCatch(
      r38_jmbayes2_diagnostics(bundle, r38_jmbayes2_production_control),
      error = function(condition) list(
        qualified = FALSE,
        error = conditionMessage(condition),
        gates = data.frame(
          gate = "diagnostic_error", pass = FALSE,
          stringsAsFactors = FALSE
        )
      )
    )
    predictions <- r38_jmbayes2_predictions(
      bundle, test, seed = prediction_seed,
      prediction_control = r38_jmbayes2_production_prediction_control
    )
    validity <- r38_prediction_validity(predictions, test)
    ipcw <- r38_evaluate_external_ipcw(predictions)
    tdroc <- r38_evaluate_external_tdroc(predictions)
    finite_metrics <- r38_metrics_finite(ipcw, tdroc)
    qualified <- isTRUE(diagnostic$qualified) &&
      isTRUE(validity$valid) && finite_metrics
    failures <- c(
      if (!isTRUE(diagnostic$qualified)) {
        if (nzchar(diagnostic$error %||% "")) {
          paste0("mcmc_diagnostic_error:", diagnostic$error)
        } else "mcmc_nonqualified"
      },
      if (!isTRUE(validity$valid)) {
        paste0("prediction_invalid:", validity$error)
      },
      if (!finite_metrics) "nonfinite_metrics"
    )
    list(
      method = "JMbayes2 0.6-0 (stock CRAN)",
      completed = TRUE,
      qualified = qualified,
      status = if (qualified) "qualified" else "nonqualified",
      failure_reason = paste(failures, collapse = ";"),
      elapsed_seconds = unname(proc.time()[["elapsed"]]) - started,
      lme_elapsed_seconds = unname(bundle$mixed_elapsed[["elapsed"]]),
      cox_elapsed_seconds = unname(bundle$event_elapsed[["elapsed"]]),
      jm_fit_elapsed_seconds = unname(bundle$elapsed[["elapsed"]]),
      prediction_elapsed_by_landmark =
        attr(predictions, "prediction_elapsed_seconds"),
      fit_control = fit_control,
      prediction_control = r38_jmbayes2_production_prediction_control,
      package_version = bundle$version,
      mcmc_diagnostics = diagnostic,
      fit_summary = list(
        class = class(bundle$fit),
        control = bundle$fit$control,
        global_parameter_blocks = diagnostic$global_parameter_blocks %||% character()
      ),
      marker_center = bundle$marker_center,
      marker_scale = bundle$marker_scale,
      predictions = predictions,
      prediction_validity = validity,
      external_ipcw = ipcw,
      external_tdroc = tdroc
    )
  }, error = function(condition) {
    failure <- r38_method_failure(
      "JMbayes2 0.6-0 (stock CRAN)", "fit_or_prediction", condition,
      unname(proc.time()[["elapsed"]]) - started
    )
    failure$fit_control <- fit_control
    failure$prediction_control <- r38_jmbayes2_production_prediction_control
    failure
  })
}

r38_run_prediction_replication <- function(truth_label, replication) {
  truth_label <- toupper(truth_label)
  if (!truth_label %in% r38_truth_contracts()$truth_label) {
    stop("Unknown truth label: ", truth_label)
  }
  replication <- as.integer(replication)
  started <- format(Sys.time(), tz = "UTC", usetz = TRUE)
  train <- r38_generate(
    r38_config(n = r38_protocol$prediction_n_train, split = "train"),
    r38_seed(replication, "train")
  )
  test <- r38_generate(
    r38_config(
      n = r38_protocol$prediction_n_test, split = "test", censor = TRUE
    ),
    r38_seed(replication, "test")
  )
  methods <- list(
    splineBJM = r38_run_spline_prediction(train, test),
    landmark_cox = r38_run_landmark_prediction(train, test),
    JMbayes2 = r38_run_jmbayes2_prediction(
      train, test, truth_label, replication
    )
  )
  present_predictions <- Filter(
    function(value) !is.null(value$predictions), methods
  )
  common_risk_sets <- if (length(present_predictions) < 2L) FALSE else {
    keys <- lapply(present_predictions, function(value) {
      r38_prediction_key(value$predictions)
    })
    all(vapply(keys[-1L], identical, logical(1), keys[[1L]]))
  }
  list(
    protocol = r38_protocol,
    truth = r38_truth_metadata(truth_label),
    truth_label = truth_label,
    replication = replication,
    fixed_denominator = r38_protocol$prediction_replications,
    train_seed = train$seed,
    test_seed = test$seed,
    n_train = nrow(train$subject),
    n_test = nrow(test$subject),
    censoring_fraction_train = mean(train$subject$evt == 0L),
    censoring_fraction_test = mean(test$subject$evt == 0L),
    common_risk_sets_among_completed_methods = common_risk_sets,
    methods = methods,
    started_utc = started,
    finished_utc = format(Sys.time(), tz = "UTC", usetz = TRUE)
  )
}
