## Common prediction metrics and comparators for the event-risk simulation.

r38_external_censoring_fit <- function(data) {
  survival::survfit(
    survival::Surv(resid_time, 1L - evt) ~ 1,
    data = data
  )
}

r38_external_censoring_survival <- function(fit, time, left = FALSE) {
  time <- as.numeric(time)
  if (left) {
    time <- time - sqrt(.Machine$double.eps) * pmax(1, abs(time))
  }
  time <- pmax(time, 0)
  index <- findInterval(time, fit$time)
  value <- rep(1, length(time))
  value[index > 0L] <- fit$surv[index[index > 0L]]
  value
}

r38_external_weighted_auc <- function(case_risk, control_risk,
                                      case_weight, control_weight) {
  order_index <- order(control_risk)
  control_risk <- control_risk[order_index]
  control_weight <- control_weight[order_index]
  group <- cumsum(c(TRUE, diff(control_risk) != 0))
  weight <- as.numeric(rowsum(control_weight, group, reorder = FALSE))
  value <- control_risk[!duplicated(group)]
  cumulative <- cumsum(weight)
  less_equal <- findInterval(case_risk, value)
  weight_less_equal <- ifelse(
    less_equal == 0L, 0, cumulative[pmax(less_equal, 1L)]
  )
  equal <- match(case_risk, value, nomatch = 0L)
  weight_equal <- ifelse(equal == 0L, 0, weight[pmax(equal, 1L)])
  concordance <- (
    weight_less_equal - 0.5 * weight_equal
  ) / sum(control_weight)
  stats::weighted.mean(concordance, case_weight)
}

r38_validate_prediction_rows <- function(prediction) {
  required <- c(
    "subject_id", "landmark", "horizon", "risk", "fup_time", "evt",
    "method"
  )
  if (!all(required %in% names(prediction))) {
    stop("Prediction rows lack: ",
         paste(setdiff(required, names(prediction)), collapse = ", "))
  }
  if (any(!is.finite(prediction$risk)) ||
      any(prediction$risk < -1e-12 | prediction$risk > 1 + 1e-12)) {
    stop("Prediction rows contain invalid risk values")
  }
  key <- prediction[, c("subject_id", "landmark", "horizon", "method")]
  if (anyDuplicated(key)) stop("Prediction keys are not unique")
  invisible(TRUE)
}

r38_prediction_key <- function(prediction) {
  key <- data.frame(
    subject_id = as.character(prediction$subject_id),
    landmark = as.numeric(prediction$landmark),
    horizon = as.numeric(prediction$horizon),
    stringsAsFactors = FALSE
  )
  key <- key[do.call(order, key), , drop = FALSE]
  rownames(key) <- NULL
  key
}

## Cross-node repeats can differ in wall-clock attributes and at roundoff
## level even with identical seeds, inputs, algorithms, and thread contracts.
## The R67 repeat gate therefore compares the complete scientific prediction
## table while excluding only the explicitly volatile elapsed-time attribute.
## Every non-risk column and every stable attribute remains exact; risks must
## agree to an absolute tolerance far below report or estimand precision.
r67_prediction_repeat_comparison <- function(primary, repeated,
                                               risk_tolerance = 1e-10) {
  if (!is.data.frame(primary) || !is.data.frame(repeated) ||
      !identical(names(primary), names(repeated)) ||
      !"risk" %in% names(primary) || nrow(primary) != nrow(repeated)) {
    return(list(
      pass = FALSE, stable_attributes_equal = FALSE,
      nonrisk_columns_equal = FALSE, max_abs_risk_difference = Inf
    ))
  }
  stable_attributes <- function(value) {
    attributes(value)[setdiff(
      names(attributes(value)),
      c("names", "row.names", "class", "prediction_elapsed_seconds")
    )]
  }
  nonrisk <- setdiff(names(primary), "risk")
  risk_pattern_equal <- identical(is.na(primary$risk), is.na(repeated$risk))
  finite <- is.finite(primary$risk) & is.finite(repeated$risk)
  max_difference <- if (!risk_pattern_equal || !all(finite)) {
    Inf
  } else if (!length(primary$risk)) {
    0
  } else {
    max(abs(primary$risk - repeated$risk))
  }
  attributes_equal <- identical(
    stable_attributes(primary), stable_attributes(repeated)
  )
  nonrisk_equal <- identical(primary[nonrisk], repeated[nonrisk])
  list(
    pass = attributes_equal && nonrisk_equal &&
      is.finite(max_difference) && max_difference <= risk_tolerance,
    stable_attributes_equal = attributes_equal,
    nonrisk_columns_equal = nonrisk_equal,
    max_abs_risk_difference = max_difference
  )
}

r67_diagnostic_repeat_equal <- function(primary, repeated, method_key,
                                         spline_tolerance = 1e-8) {
  if (identical(method_key, "JMbayes2")) {
    identical(primary, repeated)
  } else {
    isTRUE(all.equal(
      primary, repeated, tolerance = spline_tolerance,
      check.attributes = TRUE
    ))
  }
}

r67_runtime_metadata_recorded <- function(value, method_key) {
  method <- value$method
  elapsed <- method$elapsed_seconds
  if (identical(method_key, "JMbayes2")) {
    prediction_elapsed <- attr(
      method$predictions, "prediction_elapsed_seconds", exact = TRUE
    )
    all(is.finite(c(
      elapsed, method$lme_elapsed_seconds, method$cox_elapsed_seconds,
      method$jm_fit_elapsed_seconds, prediction_elapsed
    )))
  } else {
    all(is.finite(c(elapsed, method$fit_elapsed_seconds)))
  }
}

r38_expected_prediction_key <- function(test) {
  rows <- lapply(r38_protocol$landmarks, function(landmark) {
    ids <- test$subject$subject_id[test$subject$fup_time > landmark]
    data.frame(
      subject_id = rep(as.character(ids), times = length(r38_protocol$horizons)),
      landmark = landmark,
      horizon = rep(r38_protocol$horizons, each = length(ids)),
      stringsAsFactors = FALSE
    )
  })
  r38_prediction_key(do.call(rbind, rows))
}

r38_prediction_monotone <- function(prediction, tolerance = 1e-10) {
  groups <- split(
    prediction$risk,
    interaction(
      prediction$method, prediction$landmark, prediction$subject_id,
      drop = TRUE, lex.order = TRUE
    )
  )
  all(vapply(groups, function(value) {
    all(diff(value) >= -tolerance)
  }, logical(1)))
}

r38_prediction_validity <- function(prediction, test) {
  value <- tryCatch({
    r38_validate_prediction_rows(prediction)
    expected <- r38_expected_prediction_key(test)
    observed <- r38_prediction_key(prediction)
    gates <- data.frame(
      gate = c(
        "exact_risk_set", "finite_unit_interval_risk",
        "unique_subject_landmark_horizon", "horizon_monotonicity",
        "no_horizon_zero"
      ),
      pass = c(
        identical(observed, expected),
        all(is.finite(prediction$risk)) &&
          all(prediction$risk >= 0 & prediction$risk <= 1),
        !anyDuplicated(prediction[, c(
          "subject_id", "landmark", "horizon", "method"
        )]),
        r38_prediction_monotone(prediction),
        all(prediction$horizon %in% r38_protocol$horizons) &&
          !any(abs(prediction$horizon) <= 1e-12)
      ),
      stringsAsFactors = FALSE
    )
    list(valid = all(gates$pass), gates = gates, error = "")
  }, error = function(condition) {
    list(
      valid = FALSE,
      gates = data.frame(gate = "prediction_validation_error", pass = FALSE),
      error = conditionMessage(condition)
    )
  })
  value
}

## Common evaluation-marginal cumulative/dynamic IPCW implementation. This is
## deliberately outside splineBJM and is applied without method-specific code.
r38_evaluate_external_ipcw <- function(prediction, min_censoring = 1e-6) {
  prediction <- as.data.frame(prediction)
  r38_validate_prediction_rows(prediction)
  cells <- split(
    seq_len(nrow(prediction)),
    interaction(
      prediction$method, prediction$landmark, prediction$horizon,
      drop = TRUE, lex.order = TRUE
    )
  )
  output <- lapply(cells, function(index) {
    data <- prediction[index, , drop = FALSE]
    data$resid_time <- data$fup_time - data$landmark
    horizon <- unique(data$horizon)
    landmark <- unique(data$landmark)
    method <- unique(data$method)
    stopifnot(
      length(horizon) == 1L, length(landmark) == 1L, length(method) == 1L
    )
    case <- data$evt == 1L & data$resid_time <= horizon
    control <- data$resid_time > horizon
    censor_fit <- r38_external_censoring_fit(data)
    case_g <- r38_external_censoring_survival(
      censor_fit, data$resid_time[case], left = TRUE
    )
    control_g <- r38_external_censoring_survival(
      censor_fit, rep(horizon, sum(control)), left = FALSE
    )
    case_weight <- 1 / pmax(case_g, min_censoring)
    control_weight <- 1 / pmax(control_g, min_censoring)
    weight <- numeric(nrow(data))
    weight[case] <- case_weight
    weight[control] <- control_weight
    known <- case | control
    status <- paste(
      c(if (!any(case)) "no_cases", if (!any(control)) "no_controls"),
      collapse = ";"
    )
    if (!nzchar(status)) status <- "ok"
    data.frame(
      method = method,
      landmark = landmark,
      horizon = horizon,
      AUC = if (status == "ok") {
        r38_external_weighted_auc(
          data$risk[case], data$risk[control],
          case_weight, control_weight
        )
      } else NA_real_,
      BS = if (any(known)) {
        sum(weight * (as.numeric(case) - data$risk)^2) / nrow(data)
      } else NA_real_,
      n_at_risk = nrow(data),
      n_event = sum(case),
      n_control = sum(control),
      n_censored_before_horizon = sum(!known),
      max_ipcw = if (any(known)) max(weight[known]) else NA_real_,
      ipcw_floor_count = sum(c(case_g, control_g) < min_censoring),
      backend = "external_ipcw",
      weight_source = "evaluation:marginal",
      status = status,
      stringsAsFactors = FALSE
    )
  })
  result <- do.call(rbind, output)
  rownames(result) <- NULL
  result[order(result$method, result$landmark, result$horizon), ]
}

r38_evaluate_external_tdroc <- function(prediction, span = 0.1,
                                        n_grid = 1000L) {
  if (!requireNamespace("tdROC", quietly = TRUE)) {
    stop("External tdROC evaluation requires the tdROC package")
  }
  prediction <- as.data.frame(prediction)
  r38_validate_prediction_rows(prediction)
  cells <- split(
    seq_len(nrow(prediction)),
    interaction(
      prediction$method, prediction$landmark, prediction$horizon,
      drop = TRUE, lex.order = TRUE
    )
  )
  output <- lapply(cells, function(index) {
    data <- prediction[index, , drop = FALSE]
    residual_time <- data$fup_time - data$landmark
    case <- data$evt == 1L & residual_time <= data$horizon
    control <- residual_time > data$horizon
    status <- paste(
      c(if (!any(case)) "no_cases", if (!any(control)) "no_controls"),
      collapse = ";"
    )
    if (!nzchar(status)) status <- "ok"
    metric <- if (status == "ok") {
      function_call <- tdROC::tdROC
      environment_call <- new.env(parent = environment(function_call))
      environment_call$Surv <- survival::Surv
      environment(function_call) <- environment_call
      environment_call$tdROC <- function_call
      value <- suppressMessages(function_call(
        X = data$risk,
        Y = residual_time,
        delta = data$evt,
        tau = unique(data$horizon),
        span = span,
        n.grid = as.integer(n_grid),
        nboot = 0L,
        method = "both",
        output = "both"
      ))
      c(
        AUC = as.numeric(value$main_res$AUC.empirical),
        AUC_integral = as.numeric(value$main_res$AUC.integral),
        BS = as.numeric(value$calibration_res[["BrierScore"]])
      )
    } else c(AUC = NA_real_, AUC_integral = NA_real_, BS = NA_real_)
    data.frame(
      method = unique(data$method),
      landmark = unique(data$landmark),
      horizon = unique(data$horizon),
      AUC = unname(metric[["AUC"]]),
      AUC_integral = unname(metric[["AUC_integral"]]),
      BS = unname(metric[["BS"]]),
      n_at_risk = nrow(data),
      n_event = sum(case),
      n_control = sum(control),
      backend = "tdROC",
      status = status,
      stringsAsFactors = FALSE
    )
  })
  result <- do.call(rbind, output)
  rownames(result) <- NULL
  result[order(result$method, result$landmark, result$horizon), ]
}

r38_landmark_features <- function(simulation, landmark, ids) {
  ids <- as.character(ids)
  history <- data.table::as.data.table(simulation$long)[
    subject_id %in% ids & time <= landmark
  ]
  data.table::setorder(history, subject_id, oc, time)
  marker <- history[, {
    centered <- time - mean(time)
    denominator <- sum(centered^2)
    list(
      last_value = y[[.N]],
      marker_slope = if (denominator > 0) {
        sum(centered * y) / denominator
      } else 0
    )
  }, by = .(subject_id, oc)]
  marker <- data.table::dcast(
    marker,
    subject_id ~ oc,
    value.var = c("last_value", "marker_slope"),
    sep = "_"
  )
  baseline <- data.table::as.data.table(simulation$subject)[
    subject_id %in% ids, .(subject_id, x1, x2)
  ]
  feature <- merge(baseline, marker, by = "subject_id", all.x = TRUE,
                   sort = FALSE)
  feature <- feature[match(ids, subject_id)]
  marker_columns <- c(
    paste0("last_value_", r38_protocol$markers),
    paste0("marker_slope_", r38_protocol$markers)
  )
  if (!all(marker_columns %in% names(feature))) {
    stop("Landmark history is missing one or more of the five biomarkers")
  }
  for (name in c("x1", "x2", marker_columns)) {
    feature[[name]] <- as.numeric(feature[[name]])
  }
  numeric_columns <- c("x1", "x2", marker_columns)
  if (any(!is.finite(as.matrix(feature[, ..numeric_columns])))) {
    stop("Non-finite landmark feature")
  }
  as.data.frame(feature)
}

r38_landmark_predictions <- function(train, test, return_bundle = FALSE) {
  rows <- list()
  fits <- list()
  elapsed_by_landmark <- numeric()
  for (landmark in r38_protocol$landmarks) {
    train_ids <- train$subject$subject_id[train$subject$fup_time > landmark]
    test_ids <- test$subject$subject_id[test$subject$fup_time > landmark]
    train_feature <- r38_landmark_features(train, landmark, train_ids)
    test_feature <- r38_landmark_features(test, landmark, test_ids)
    train_outcome <- as.data.frame(train$subject)[
      match(train_ids, train$subject$subject_id),
      c("subject_id", "fup_time", "evt")
    ]
    train_outcome$resid_time <- train_outcome$fup_time - landmark
    analysis <- merge(
      train_outcome, train_feature, by = "subject_id", sort = FALSE
    )
    marker_terms <- paste0("last_value_", r38_protocol$markers)
    landmark_formula <- stats::reformulate(
      c("x1", "x2", marker_terms),
      response = "survival::Surv(resid_time, evt)"
    )
    fit_elapsed <- system.time({
      fit <- survival::coxph(
        landmark_formula,
        data = analysis,
        ties = "efron",
        singular.ok = TRUE,
        x = TRUE,
        y = TRUE,
        model = TRUE
      )
    })
    elapsed_by_landmark[as.character(landmark)] <-
      unname(fit_elapsed[["elapsed"]])
    fits[[as.character(landmark)]] <- fit
    if (any(!is.finite(stats::coef(fit)))) {
      stop("Landmark Cox has non-finite coefficients")
    }
    base_hazard <- survival::basehaz(fit, centered = FALSE)
    base_hazard <- base_hazard[order(base_hazard$time), , drop = FALSE]
    cumulative <- vapply(r38_protocol$horizons, function(horizon) {
      location <- findInterval(horizon, base_hazard$time)
      if (location < 1L) 0 else base_hazard$hazard[[location]]
    }, numeric(1))
    lp <- as.numeric(stats::predict(
      fit, newdata = test_feature, type = "lp", reference = "zero"
    ))
    risk <- 1 - exp(-outer(exp(lp), cumulative))
    risk <- matrix(
      pmin(1, pmax(0, as.numeric(risk))),
      nrow = length(test_ids), ncol = length(cumulative)
    )
    subject <- as.data.frame(test$subject)[
      match(test_ids, test$subject$subject_id),
      c("subject_id", "fup_time", "evt", "x1", "x2")
    ]
    rows[[length(rows) + 1L]] <- data.frame(
      subject_id = rep(subject$subject_id, times = length(cumulative)),
      landmark = landmark,
      horizon = rep(r38_protocol$horizons, each = nrow(subject)),
      risk = as.vector(risk),
      fup_time = rep(subject$fup_time, times = length(cumulative)),
      evt = rep(subject$evt, times = length(cumulative)),
      x1 = rep(subject$x1, times = length(cumulative)),
      x2 = rep(subject$x2, times = length(cumulative)),
      method = "landmark_cox",
      stringsAsFactors = FALSE
    )
  }
  result <- do.call(rbind, rows)
  rownames(result) <- NULL
  r38_validate_prediction_rows(result)
  if (isTRUE(return_bundle)) {
    list(
      predictions = result,
      fits = fits,
      elapsed_by_landmark = elapsed_by_landmark
    )
  } else result
}

r38_spline_prediction_bundle <- function(run, test) {
  standardized_test <- r63_standardize_baseline(
    test$long, recipe = run$baseline_recipe
  )
  prediction <- stats::predict(
    run$model,
    newdata = standardized_test$data,
    landmark = r38_protocol$landmarks,
    horizon = r38_protocol$horizons,
    step = 0.25
  )
  tidy <- as.data.frame(prediction)
  names(tidy)[names(tidy) == "event"] <- "evt"
  tidy$method <- "splineBJM"
  r38_validate_prediction_rows(tidy)
  native_ipcw <- splineBJM::sbjm_evaluate(
    prediction,
    backend = "ipcw",
    censoring = "marginal",
    ipcw_source = "evaluation"
  )
  native_tdroc <- splineBJM::sbjm_evaluate(
    prediction,
    backend = "tdROC"
  )
  external_ipcw <- r38_evaluate_external_ipcw(tidy)
  native_key <- native_ipcw[order(
    native_ipcw$landmark, native_ipcw$horizon
  ), ]
  external_key <- external_ipcw[order(
    external_ipcw$landmark, external_ipcw$horizon
  ), ]
  parity_error <- max(abs(c(
    native_key$AUC - external_key$AUC,
    native_key$BS - external_key$BS
  )), na.rm = TRUE)
  list(
    prediction_object = prediction,
    predictions = tidy,
    native_ipcw = native_ipcw,
    native_tdroc = native_tdroc,
    external_ipcw = external_ipcw,
    external_ipcw_parity_error = parity_error,
    baseline_prediction_recipe = run$baseline_recipe,
    baseline_prediction_summary = standardized_test$summary
  )
}

r38_jmbayes2_sentinel_control <- list(
  n_chains = 1L,
  n_iter = 400L,
  n_burnin = 100L,
  n_thin = 1L,
  GK_k = 7L,
  seed = 2026083491L
)

r38_jmbayes2_sentinel_prediction_control <- list(
  n_samples = 50L,
  n_mcmc = 20L,
  cores = 1L,
  seed = 2026083492L
)

## Sealed by the preproduction GPT Pro review. These controls are deliberately
## distinct from the short software sentinel above and are never adapted after
## diagnostics are observed.
r38_jmbayes2_production_control <- list(
  GK_k = 15L,
  n_chains = 3L,
  n_iter = 8000L,
  n_burnin = 2000L,
  n_thin = 6L,
  cores = 1L,
  parallel = "snow",
  save_random_effects = FALSE,
  save_logLik_contributions = FALSE
)

r38_jmbayes2_production_prediction_control <- list(
  n_samples = 200L,
  n_mcmc = 55L,
  cores = 1L
)

r38_jmbayes2_seed <- function(truth_label, replication,
                              stage = c("fit", "prediction")) {
  stage <- match.arg(stage)
  truth_label <- toupper(as.character(truth_label))
  truth_offset <- c(C0 = 100000L, DT2 = 200000L)[truth_label]
  if (length(truth_offset) != 1L || is.na(truth_offset)) {
    stop("JMbayes2 seed truth_label must be one of C0 or DT2")
  }
  replication <- as.integer(replication)
  if (!is.finite(replication) || replication < 1L) {
    stop("replication must be a positive integer")
  }
  stage_offset <- if (stage == "fit") 17L else 53L
  as.integer((202608380L + unname(truth_offset) +
    100L * replication + stage_offset) %% 2147483000L + 1L)
}

r38_jmbayes2_wide_longitudinal <- function(simulation, ids = NULL,
                                            landmark = Inf) {
  long <- data.table::as.data.table(simulation$long)
  if (!is.null(ids)) {
    long <- long[subject_id %in% as.character(ids)]
  }
  long <- long[time <= landmark]
  wide <- data.table::dcast(
    long,
    subject_id + time + x1 + x2 ~ oc,
    value.var = "y"
  )
  expected <- c("subject_id", "time", "x1", "x2", r38_protocol$markers)
  if (!all(expected %in% names(wide))) {
    stop("JMbayes2 wide longitudinal data lacks one or more biomarkers")
  }
  data.table::setorder(wide, subject_id, time)
  as.data.frame(wide[, ..expected])
}

r38_jmbayes2_fit <- function(train, control = r38_jmbayes2_sentinel_control) {
  if (!requireNamespace("JMbayes2", quietly = TRUE)) {
    stop("JMbayes2 is not installed in the active private library")
  }
  longitudinal <- r38_jmbayes2_wide_longitudinal(train)
  subject <- as.data.frame(train$subject)
  center <- stats::setNames(
    vapply(r38_protocol$markers, function(marker) {
      mean(longitudinal[[marker]])
    }, numeric(1)),
    r38_protocol$markers
  )
  scale <- stats::setNames(
    vapply(r38_protocol$markers, function(marker) {
      stats::sd(longitudinal[[marker]])
    }, numeric(1)),
    r38_protocol$markers
  )
  if (any(!is.finite(center)) || any(!is.finite(scale)) || any(scale <= 0)) {
    stop("Invalid marker-specific JMbayes2 standardization")
  }
  response_names <- paste0("y_", r38_protocol$markers, "_std")
  for (index in seq_along(r38_protocol$markers)) {
    marker <- r38_protocol$markers[index]
    longitudinal[[response_names[index]]] <-
      (longitudinal[[marker]] - center[[marker]]) / scale[[marker]]
  }
  mixed_elapsed <- system.time({
    mixed <- lapply(response_names, function(response) {
      nlme::lme(
        stats::reformulate(c("time", "x1", "x2"), response = response),
        random = ~ time | subject_id,
        data = longitudinal,
        control = nlme::lmeControl(opt = "optim", returnObject = TRUE)
      )
    })
  })
  names(mixed) <- r38_protocol$markers
  event_elapsed <- system.time({
    event <- survival::coxph(
      survival::Surv(fup_time, evt) ~ x1 + x2,
      data = subject,
      ties = "breslow",
      x = TRUE,
      model = TRUE
    )
  })
  if (any(!vapply(mixed, function(value) {
        all(is.finite(nlme::fixef(value)))
      }, logical(1))) ||
      any(!is.finite(stats::coef(event)))) {
    stop("JMbayes2 prerequisite LME/Cox coefficients are non-finite")
  }
  arguments <- c(
    list(
      Surv_object = event,
      Mixed_objects = unname(mixed),
      time_var = "time",
      data_Surv = subject,
      id_var = "subject_id"
    ),
    control
  )
  elapsed <- system.time({
    fit <- do.call(JMbayes2::jm, arguments)
  })
  list(
    fit = fit,
    mixed = mixed,
    event = event,
    marker_center = center,
    marker_scale = scale,
    control = control,
    mixed_elapsed = mixed_elapsed,
    event_elapsed = event_elapsed,
    elapsed = elapsed,
    version = as.character(utils::packageVersion("JMbayes2"))
  )
}

r38_jmbayes2_predictions <- function(
    bundle, test, seed = 2026083492L,
    prediction_control = r38_jmbayes2_sentinel_prediction_control) {
  rows <- list()
  elapsed_by_landmark <- numeric()
  for (landmark in r38_protocol$landmarks) {
    ids <- test$subject$subject_id[test$subject$fup_time > landmark]
    history <- r38_jmbayes2_wide_longitudinal(
      test, ids = ids, landmark = landmark
    )
    response_names <- paste0("y_", r38_protocol$markers, "_std")
    for (index in seq_along(r38_protocol$markers)) {
      marker <- r38_protocol$markers[index]
      history[[response_names[index]]] <-
        (history[[marker]] - bundle$marker_center[[marker]]) /
        bundle$marker_scale[[marker]]
    }
    event_data <- as.data.frame(test$subject)[
      match(ids, test$subject$subject_id),
    ]
    event_data$fup_time <- landmark
    event_data$evt <- 0L
    ## JMbayes2 evaluates the longitudinal design at event-prediction times;
    ## supply all longitudinal formula variables in newdataE as documented.
    event_data$time <- landmark
    for (response in response_names) event_data[[response]] <- 0
    predict_arguments <- modifyList(list(
      return_newdata = TRUE,
      use_Y = TRUE,
      parallel = "snow",
      cores = 1L,
      seed = as.integer(seed + landmark)
    ), prediction_control)
    predict_arguments$seed <- as.integer(seed + landmark)
    prediction_elapsed <- system.time({
      prediction <- stats::predict(
        bundle$fit,
        newdata = list(newdataL = history, newdataE = event_data),
        times = landmark + r38_protocol$horizons,
        process = "event",
        control = predict_arguments
      )
    })
    elapsed_by_landmark[as.character(landmark)] <-
      unname(prediction_elapsed[["elapsed"]])
    prediction <- as.data.frame(prediction)
    if (!all(c("subject_id", "fup_time", "pred_CIF") %in%
             names(prediction))) {
      stop("Unexpected JMbayes2 prediction schema")
    }
    ## JMbayes2 includes the conditioning time itself in event predictions.
    ## The sealed R38 estimands are horizons 1, 2, and 3 only, so discard the
    ## horizon-zero bookkeeping row before applying the common evaluators.
    target_times <- landmark + r38_protocol$horizons
    keep <- vapply(
      prediction$fup_time,
      function(value) any(abs(value - target_times) <= 1e-10),
      logical(1)
    )
    prediction <- prediction[keep, , drop = FALSE]
    if (!nrow(prediction)) {
      stop("JMbayes2 returned no rows at the sealed prediction horizons")
    }
    expected_rows <- length(ids) * length(target_times)
    if (nrow(prediction) != expected_rows) {
      stop("JMbayes2 target-time row count mismatch: expected ",
           expected_rows, ", observed ", nrow(prediction))
    }
    target_counts <- vapply(target_times, function(value) {
      sum(abs(prediction$fup_time - value) <= 1e-10)
    }, integer(1))
    if (any(target_counts != length(ids)) ||
        anyDuplicated(prediction[, c("subject_id", "fup_time")])) {
      stop("JMbayes2 did not return exactly one row per subject/target time")
    }
    actual <- as.data.frame(test$subject)[
      match(prediction$subject_id, test$subject$subject_id),
      c("subject_id", "fup_time", "evt", "x1", "x2")
    ]
    rows[[length(rows) + 1L]] <- data.frame(
      subject_id = prediction$subject_id,
      landmark = landmark,
      horizon = prediction$fup_time - landmark,
      risk = prediction$pred_CIF,
      fup_time = actual$fup_time,
      evt = actual$evt,
      x1 = actual$x1,
      x2 = actual$x2,
      method = "JMbayes2 0.6-0 (stock CRAN)",
      stringsAsFactors = FALSE
    )
  }
  result <- do.call(rbind, rows)
  rownames(result) <- NULL
  r38_validate_prediction_rows(result)
  attr(result, "prediction_elapsed_seconds") <- elapsed_by_landmark
  attr(result, "prediction_control") <- prediction_control
  result
}

r38_jmbayes2_global_mcmc_names <- function(fit) {
  prefixes <- c(
    "betas", "sigmas", "D", "bs_gammas", "tau_bs_gammas",
    "gammas", "alphas"
  )
  names(fit$mcmc)[vapply(names(fit$mcmc), function(value) {
    any(startsWith(value, prefixes))
  }, logical(1))]
}

r38_jmbayes2_diagnostics <- function(
    bundle, expected_control = r38_jmbayes2_production_control,
    rhat_point_limit = 1.05, rhat_upper_limit = NULL,
    ess_minimum = 100) {
  fit <- bundle$fit
  global_names <- r38_jmbayes2_global_mcmc_names(fit)
  expected_draws <- length(seq.int(
    1L,
    expected_control$n_iter - expected_control$n_burnin,
    by = expected_control$n_thin
  ))
  draw_table <- do.call(rbind, lapply(global_names, function(parameter) {
    chain <- fit$mcmc[[parameter]]
    data.frame(
      parameter_block = parameter,
      chain = seq_along(chain),
      draws = vapply(chain, nrow, integer(1)),
      finite = vapply(chain, function(value) {
        all(is.finite(as.numeric(value)))
      }, logical(1)),
      stringsAsFactors = FALSE
    )
  }))
  diagnostic_rows <- lapply(global_names, function(parameter) {
    chain <- fit$mcmc[[parameter]]
    value <- tryCatch({
      gelman <- coda::gelman.diag(
        chain, autoburnin = FALSE, multivariate = FALSE
      )$psrf
      ess <- coda::effectiveSize(chain)
      if (is.null(dim(gelman))) {
        gelman <- matrix(gelman, nrow = 1L,
                         dimnames = list(names(ess),
                                         c("Point est.", "Upper C.I.")))
      }
      parameter_names <- rownames(gelman)
      if (is.null(parameter_names)) {
        parameter_names <- paste0(parameter, "[", seq_len(nrow(gelman)), "]")
      }
      data.frame(
        parameter_block = parameter,
        parameter = parameter_names,
        rhat_point = as.numeric(gelman[, 1L]),
        rhat_upper = as.numeric(gelman[, 2L]),
        ess = as.numeric(ess),
        diagnostic_error = "",
        stringsAsFactors = FALSE
      )
    }, error = function(condition) {
      width <- if (length(chain) && !is.null(ncol(chain[[1L]]))) {
        ncol(chain[[1L]])
      } else 1L
      data.frame(
        parameter_block = parameter,
        parameter = paste0(parameter, "[", seq_len(width), "]"),
        rhat_point = NA_real_, rhat_upper = NA_real_, ess = NA_real_,
        diagnostic_error = conditionMessage(condition),
        stringsAsFactors = FALSE
      )
    })
    value
  })
  diagnostic_table <- do.call(rbind, diagnostic_rows)

  ## In this exact RI/RIS model every fixed effect belongs to the hierarchical
  ## centering formulation: has_tilde_betas is all zero, the fixed effects are
  ## Gibbs sampled, and JMbayes2 stores exact zero `betas` acceptance-rate
  ## placeholders. Keep beta draws in R-hat/ESS, but exclude only this
  ## source-proven placeholder from the MH gate. Any unexpected sampler schema
  ## fails closed.
  has_tilde_betas <- as.integer(fit$model_data$has_tilde_betas)
  beta_acceptance <- as.numeric(fit$acc_rates$betas)
  expected_sampler_schema <- length(has_tilde_betas) > 0L &&
    all(has_tilde_betas == 0L) && length(beta_acceptance) > 0L &&
    all(is.finite(beta_acceptance)) && all(beta_acceptance == 0)

  ## Subject-specific b is recorded separately by JMbayes2 but is not used for
  ## global MCMC qualification. Absent recurrent-event blocks are excluded.
  active_acceptance <- intersect(
    c("bs_gammas", "gammas", "alphas", "L", "sds", "sigmas"),
    names(fit$acc_rates)
  )
  acceptance_table <- do.call(rbind, lapply(active_acceptance, function(block) {
    value <- as.numeric(fit$acc_rates[[block]])
    data.frame(
      parameter_block = block,
      index = seq_along(value),
      acceptance_rate = value,
      stringsAsFactors = FALSE
    )
  }))

  exact_control <- identical(as.integer(fit$control$n_chains),
                             as.integer(expected_control$n_chains)) &&
    identical(as.integer(fit$control$n_iter),
              as.integer(expected_control$n_iter)) &&
    identical(as.integer(fit$control$n_burnin),
              as.integer(expected_control$n_burnin)) &&
    identical(as.integer(fit$control$n_thin),
              as.integer(expected_control$n_thin)) &&
    identical(as.integer(fit$control$GK_k),
              as.integer(expected_control$GK_k))
  exact_chains_and_draws <- nrow(draw_table) > 0L &&
    all(draw_table$chain <= expected_control$n_chains) &&
    all(vapply(split(draw_table$chain, draw_table$parameter_block),
               length, integer(1)) == expected_control$n_chains) &&
    all(draw_table$draws == expected_draws)
  finite_draws <- nrow(draw_table) > 0L && all(draw_table$finite)
  finite_diagnostics <- nrow(diagnostic_table) > 0L &&
    all(is.finite(c(diagnostic_table$rhat_point,
                    diagnostic_table$rhat_upper,
                    diagnostic_table$ess))) &&
    all(!nzchar(diagnostic_table$diagnostic_error))
  upper_gate_enabled <- length(rhat_upper_limit) == 1L &&
    is.finite(rhat_upper_limit)
  rhat_pass <- finite_diagnostics &&
    max(diagnostic_table$rhat_point) < rhat_point_limit &&
    (!upper_gate_enabled ||
       max(diagnostic_table$rhat_upper) < rhat_upper_limit)
  ess_pass <- finite_diagnostics && min(diagnostic_table$ess) >= ess_minimum
  acceptance_pass <- nrow(acceptance_table) > 0L &&
    all(is.finite(acceptance_table$acceptance_rate)) &&
    all(acceptance_table$acceptance_rate > 0)
  gates <- data.frame(
    gate = c(
      "exact_production_control", "exact_chain_and_draw_count",
      "finite_global_draws", "finite_complete_rhat_ess",
      if (upper_gate_enabled) "rhat_point_and_upper" else
        "rhat_point_upper_recorded_not_gated", "minimum_global_ess",
      "expected_gibbs_beta_placeholder_schema",
      "finite_nonzero_actual_MH_acceptance"
    ),
    pass = c(
      exact_control, exact_chains_and_draws, finite_draws,
      finite_diagnostics, rhat_pass, ess_pass, expected_sampler_schema,
      acceptance_pass
    ),
    stringsAsFactors = FALSE
  )
  list(
    qualified = all(gates$pass),
    qualification_thresholds = list(
      rhat_point_limit = rhat_point_limit,
      upper_rhat_gate_enabled = upper_gate_enabled,
      rhat_upper_limit = if (upper_gate_enabled) rhat_upper_limit else NULL,
      ess_minimum = ess_minimum
    ),
    expected_draws_per_chain = expected_draws,
    global_parameter_blocks = global_names,
    draw_table = draw_table,
    diagnostic_table = diagnostic_table,
    acceptance_table = acceptance_table,
    excluded_acceptance_placeholders = data.frame(
      parameter_block = "betas",
      has_tilde_betas = paste(has_tilde_betas, collapse = ","),
      acceptance_values = paste(beta_acceptance, collapse = ","),
      schema_pass = expected_sampler_schema,
      stringsAsFactors = FALSE
    ),
    gates = gates,
    maxima = list(
      rhat_point = if (finite_diagnostics) max(diagnostic_table$rhat_point) else NA_real_,
      rhat_upper = if (finite_diagnostics) max(diagnostic_table$rhat_upper) else NA_real_,
      minimum_ess = if (finite_diagnostics) min(diagnostic_table$ess) else NA_real_
    )
  )
}
