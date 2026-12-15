## R67 four-method adapters layered on paired DT2 cohorts.

## The protected Shen--Li implementation constructs several formulas with an
## unqualified Surv() symbol. Bind that symbol in the adapter environment so
## the protected vendor source remains byte-for-byte unchanged.
if (!requireNamespace("survival", quietly = TRUE)) {
  stop("survival is required by the protected Shen--Li adapter")
}
if (!requireNamespace("data.table", quietly = TRUE)) {
  stop("data.table is required by the protected Shen--Li adapter")
}
Surv <- survival::Surv
as.data.table <- data.table::as.data.table

r43_protocol <- modifyList(r38_protocol, list(
  id = "spline_bjm_v1.5_dual_increasing_four_method_prediction_r67",
  revision = "R67",
  methods = c("splineBJM", "SLBJM", "landmark_cox", "JMbayes2"),
  minimum_spline_usable = 95L,
  minimum_slbjm_usable = 95L,
  minimum_landmark_usable = 100L,
  minimum_jmbayes2_usable = 95L,
  slbjm_source_sha256 =
    "499c3cc140b5fac7bf041ee9a6136082b905b8ec74733cdd8e09eb9ff932079f",
  slbjm_reference =
    "Shen and Li (2021), Statistics in Medicine 40:4395-4409, doi:10.1002/sim.9037",
  slbjm_tau = 9,
  slbjm_K = 10L,
  slbjm_maxit = 80L,
  slbjm_tol = 1e-4,
  slbjm_n_quad = 30L,
  jmbayes2_contract_K1 = list(
    GK_k = 15L,
    n_chains = 3L,
    n_iter = 24000L,
    n_burnin = 6000L,
    n_thin = 18L,
    cores = 3L,
    parallel = "snow",
    save_random_effects = FALSE,
    save_logLik_contributions = FALSE
  ),
  jmbayes2_contract_K5 = list(
    GK_k = 15L,
    n_chains = 3L,
    n_iter = 96000L,
    n_burnin = 24000L,
    n_thin = 72L,
    cores = 3L,
    parallel = "snow",
    save_random_effects = FALSE,
    save_logLik_contributions = FALSE
  ),
  jmbayes2_diagnostic_contract = list(
    rhat_point_limit = 1.05,
    use_upper_rhat_gate = FALSE,
    ess_minimum = 100,
    upper_rhat_recorded = TRUE
  ),
  jmbayes2_prediction_contract = list(
    n_samples = 200L,
    n_mcmc = 55L,
    cores = 1L
  ),
  jmbayes2_interpretation =
    paste(
      "primary only when the globally sealed MCMC gate passes;",
      "fit chains use the sealed three-core PSOCK execution contract;",
      "R67 restores the fully tested R65 K-specific trajectories and",
      "retains exactly 1000 draws per chain; classical upper-CI R-hat",
      "is recorded but qualification uses point R-hat and ESS"
    )
))

## Make the copied R38 helpers emit the R43 protocol identifier while retaining
## their already-tested implementation and deterministic seed mapping.
r38_protocol <- r43_protocol

r43_jmbayes2_contract_for_K <- function(K = r43_protocol$K) {
  if (as.integer(K) == 1L) r43_protocol$jmbayes2_contract_K1 else
    r43_protocol$jmbayes2_contract_K5
}

r43_method_labels <- c(
  splineBJM = "splineBJM",
  SLBJM = "SLBJM (Shen & Li)",
  landmark_cox = "Landmark Cox",
  JMbayes2 = "JMbayes2"
)

r43_slbjm_vars <- function() {
  list(
    y = "y", multi_var = "oc", ID_var = "subject_id",
    time_var = "time", fup = "fup_time", surv_ind = "evt",
    baseline_vars = c("x1", "x2"), surv_vars = c("x1", "x2"),
    marker_baseline_interactions = TRUE
  )
}

r43_positive_definite <- function(value, tolerance = 0) {
  is.matrix(value) && all(is.finite(value)) &&
    min(eigen(value, symmetric = TRUE, only.values = TRUE)$values) > tolerance
}

r43_slbjm_fit_spec <- function(train, vars, control, survival_fit) {
  fit_fun <- if (train$config$K == 1L) {
    r53_slbjm_fit_tp_em_univariate
  } else {
    slbjm_fit_tp_em
  }
  arguments <- list(
    data = train$long, est_paras = control,
    surv_object = survival_fit, tau = r43_protocol$slbjm_tau,
    K = r43_protocol$slbjm_K, maxit = r43_protocol$slbjm_maxit,
    tol = r43_protocol$slbjm_tol, re_spec = "RIS",
    cov_struct = "unstructured", convergence = "param",
    cache_static = TRUE, verbose = FALSE
  )
  if (train$config$K != 1L) arguments$vars <- vars
  list(fun = fit_fun, arguments = arguments)
}

r43_slbjm_fit <- function(train) {
  vars <- r43_slbjm_vars()
  survival_fit <- bjm_surv(train$long, vars, type = "cox")
  control <- bjm_control(
    n_grids = 5L, main_struct = "unstructured", ridge = 1e-8,
    vcov_interp = "euclid", ncores = 1L
  )
  elapsed <- system.time({
    spec <- r43_slbjm_fit_spec(train, vars, control, survival_fit)
    fit <- do.call(spec$fun, spec$arguments)
  })
  em <- fit$em
  last_rel <- if (length(em$diagnostics$param_rel_trace)) {
    tail(em$diagnostics$param_rel_trace, 1L)
  } else NA_real_
  finite_fit <- all(is.finite(c(
    em$beta, em$beta_e, em$Omega, em$Omega_e, em$sigma2, em$sigma2_e
  )))
  covariance_safe <- r43_positive_definite(em$Omega) &&
    r43_positive_definite(em$Omega_e)
  residual_safe <- all(is.finite(c(em$sigma2, em$sigma2_e))) &&
    all(c(em$sigma2, em$sigma2_e) > 0)
  list(
    fit = fit, survival = survival_fit, vars = vars,
    elapsed = elapsed,
    diagnostics = list(
      converged = isTRUE(em$converged), n_iter = as.integer(em$n_iter),
      maxit = r43_protocol$slbjm_maxit, tolerance = r43_protocol$slbjm_tol,
      last_parameter_relative_change = last_rel,
      finite_fit = finite_fit, covariance_positive_definite = covariance_safe,
      residual_variances_positive = residual_safe,
      scientific_qualified = isTRUE(em$converged) && finite_fit &&
        covariance_safe && residual_safe
    )
  )
}

r43_slbjm_predictions <- function(bundle, test) {
  rows <- list()
  elapsed_by_landmark <- numeric()
  for (landmark in r43_protocol$landmarks) {
    expected_ids <- as.character(
      test$subject$subject_id[test$subject$fup_time > landmark]
    )
    elapsed <- system.time({
      value <- stats::predict(
        bundle$fit, newdata = test$long,
        surv_object = bundle$survival, t0 = landmark,
        horizon = r43_protocol$horizons,
        lts_object = bundle$fit$lts_object,
        n_quad = r43_protocol$slbjm_n_quad,
        ncores = 1L, integrator = "gauss", verbose = FALSE
      )
    })
    elapsed_by_landmark[as.character(landmark)] <-
      unname(elapsed[["elapsed"]])
    value <- as.data.frame(value)
    if (!all(c("ID", "horizon", "prob") %in% names(value))) {
      stop("Unexpected SLBJM prediction schema")
    }
    value$ID <- as.character(value$ID)
    value <- value[value$ID %in% expected_ids, , drop = FALSE]
    expected_n <- length(expected_ids) * length(r43_protocol$horizons)
    if (nrow(value) != expected_n ||
        anyDuplicated(value[, c("ID", "horizon")])) {
      stop("SLBJM target-time row count/key mismatch")
    }
    actual <- as.data.frame(test$subject)[
      match(value$ID, test$subject$subject_id),
      c("subject_id", "fup_time", "evt", "x1", "x2")
    ]
    rows[[length(rows) + 1L]] <- data.frame(
      subject_id = value$ID,
      landmark = landmark,
      horizon = as.numeric(value$horizon),
      risk = as.numeric(value$prob),
      fup_time = actual$fup_time,
      evt = actual$evt,
      x1 = actual$x1,
      x2 = actual$x2,
      method = r43_method_labels[["SLBJM"]],
      stringsAsFactors = FALSE
    )
  }
  result <- do.call(rbind, rows)
  rownames(result) <- NULL
  ## The exact subject-wise quadrature occasionally produces a finite risk
  ## sequence with a small horizon-order violation (or an early value clipped
  ## to one) even though cumulative incidence is mathematically monotone.
  ## Apply one deterministic least-squares isotonic projection per
  ## subject-landmark. Preserve raw values and every adjustment for audit.
  result <- result[order(result$subject_id, result$landmark, result$horizon), ]
  result$raw_risk <- result$risk
  groups <- split(
    seq_len(nrow(result)),
    interaction(result$subject_id, result$landmark,
                drop = TRUE, lex.order = TRUE)
  )
  for (index in groups) {
    projected <- stats::isoreg(
      result$horizon[index], result$raw_risk[index]
    )$yf
    result$risk[index] <- pmin(1, pmax(0, projected))
  }
  projection_delta <- result$risk - result$raw_risk
  attr(result, "isotonic_projection_count") <-
    sum(abs(projection_delta) > 1e-10)
  attr(result, "isotonic_projection_max_abs") <-
    max(abs(projection_delta), na.rm = TRUE)
  r38_validate_prediction_rows(result)
  attr(result, "prediction_elapsed_seconds") <- elapsed_by_landmark
  result
}

r43_run_slbjm_prediction <- function(train, test) {
  started <- unname(proc.time()[["elapsed"]])
  tryCatch({
    bundle <- r43_slbjm_fit(train)
    prediction <- r43_slbjm_predictions(bundle, test)
    validity <- r38_prediction_validity(prediction, test)
    ipcw <- r38_evaluate_external_ipcw(prediction)
    tdroc <- r38_evaluate_external_tdroc(prediction)
    finite_metrics <- r38_metrics_finite(ipcw, tdroc)
    usable <- isTRUE(validity$valid) && finite_metrics
    scientifically_qualified <- isTRUE(
      bundle$diagnostics$scientific_qualified
    ) && usable
    list(
      method = r43_method_labels[["SLBJM"]], completed = TRUE,
      usable_prediction = usable,
      qualified = scientifically_qualified,
      status = if (scientifically_qualified) "qualified" else if (usable) {
        "usable_fixed_budget_nonconverged"
      } else "nonusable",
      failure_reason = paste(c(
        if (!bundle$diagnostics$converged) "EM_iteration_cap",
        if (!bundle$diagnostics$finite_fit) "nonfinite_fit",
        if (!bundle$diagnostics$covariance_positive_definite) {
          "covariance_not_positive_definite"
        },
        if (!bundle$diagnostics$residual_variances_positive) {
          "nonpositive_residual_variance"
        },
        if (!isTRUE(validity$valid)) paste0("prediction_invalid:", validity$error),
        if (!finite_metrics) "nonfinite_metrics"
      ), collapse = ";"),
      elapsed_seconds = unname(proc.time()[["elapsed"]]) - started,
      fit_elapsed_seconds = unname(bundle$elapsed[["elapsed"]]),
      prediction_elapsed_by_landmark =
        attr(prediction, "prediction_elapsed_seconds"),
      isotonic_projection_count =
        attr(prediction, "isotonic_projection_count"),
      isotonic_projection_max_abs =
        attr(prediction, "isotonic_projection_max_abs"),
      fit_diagnostics = bundle$diagnostics,
      fit_contract = list(
        source_sha256 = r43_protocol$slbjm_source_sha256,
        tau = r43_protocol$slbjm_tau, K = r43_protocol$slbjm_K,
        maxit = r43_protocol$slbjm_maxit, tol = r43_protocol$slbjm_tol,
        re_spec = "RIS", covariance = "unstructured"
      ),
      predictions = prediction, prediction_validity = validity,
      external_ipcw = ipcw, external_tdroc = tdroc
    )
  }, error = function(condition) {
    failure <- r38_method_failure(
      r43_method_labels[["SLBJM"]], "fit_or_prediction", condition,
      unname(proc.time()[["elapsed"]]) - started
    )
    failure$usable_prediction <- FALSE
    failure
  })
}

r43_jmbayes2_fit <- function(train, control) {
  if (!requireNamespace("JMbayes2", quietly = TRUE)) {
    stop("JMbayes2 is not installed in the active private library")
  }
  longitudinal <- r38_jmbayes2_wide_longitudinal(train)
  subject <- as.data.frame(train$subject)
  center <- stats::setNames(vapply(r43_protocol$markers, function(marker) {
    mean(longitudinal[[marker]])
  }, numeric(1)), r43_protocol$markers)
  scale <- stats::setNames(vapply(r43_protocol$markers, function(marker) {
    stats::sd(longitudinal[[marker]])
  }, numeric(1)), r43_protocol$markers)
  if (any(!is.finite(center)) || any(!is.finite(scale)) || any(scale <= 0)) {
    stop("Invalid marker-specific JMbayes2 standardization")
  }
  responses <- paste0("y_", r43_protocol$markers, "_std")
  for (index in seq_along(r43_protocol$markers)) {
    marker <- r43_protocol$markers[index]
    longitudinal[[responses[index]]] <-
      (longitudinal[[marker]] - center[[marker]]) / scale[[marker]]
  }
  lme_control <- nlme::lmeControl(
    opt = "optim", maxIter = 500L, msMaxIter = 500L, returnObject = TRUE
  )
  mixed_elapsed <- system.time({
    mixed <- lapply(responses, function(response) {
      nlme::lme(
        stats::reformulate(c("time", "x1", "x2"), response = response),
        random = ~ time | subject_id,
        data = longitudinal, na.action = stats::na.omit,
        control = lme_control
      )
    })
  })
  names(mixed) <- r43_protocol$markers
  event_elapsed <- system.time({
    event <- survival::coxph(
      survival::Surv(fup_time, evt) ~ x1 + x2,
      data = subject, ties = "breslow", x = TRUE, model = TRUE
    )
  })
  arguments <- c(list(
    Surv_object = event, Mixed_objects = unname(mixed),
    time_var = "time", data_Surv = subject, id_var = "subject_id"
  ), control)
  elapsed <- system.time({ fit <- do.call(JMbayes2::jm, arguments) })
  list(
    fit = fit, mixed = mixed, event = event,
    marker_center = center, marker_scale = scale, control = control,
    mixed_elapsed = mixed_elapsed, event_elapsed = event_elapsed,
    elapsed = elapsed,
    version = as.character(utils::packageVersion("JMbayes2"))
  )
}

r43_run_jmbayes2_prediction <- function(train, test, replication) {
  started <- unname(proc.time()[["elapsed"]])
  control <- modifyList(
    r43_jmbayes2_contract_for_K(train$config$K),
    list(seed = r38_jmbayes2_seed("DT2", replication, "fit"))
  )
  prediction_control <- modifyList(
    r43_protocol$jmbayes2_prediction_contract,
    list(seed = r38_jmbayes2_seed("DT2", replication, "prediction"))
  )
  tryCatch({
    bundle <- r43_jmbayes2_fit(train, control)
    diagnostics <- tryCatch(
      r38_jmbayes2_diagnostics(
        bundle, expected_control = control,
        rhat_point_limit =
          r43_protocol$jmbayes2_diagnostic_contract$rhat_point_limit,
        rhat_upper_limit = NULL,
        ess_minimum =
          r43_protocol$jmbayes2_diagnostic_contract$ess_minimum
      ),
      error = function(condition) list(
        qualified = FALSE, error = conditionMessage(condition),
        gates = data.frame(gate = "diagnostic_error", pass = FALSE)
      )
    )
    prediction <- r38_jmbayes2_predictions(
      bundle, test, seed = prediction_control$seed,
      prediction_control = prediction_control
    )
    prediction$method <- r43_method_labels[["JMbayes2"]]
    validity <- r38_prediction_validity(prediction, test)
    ipcw <- r38_evaluate_external_ipcw(prediction)
    tdroc <- r38_evaluate_external_tdroc(prediction)
    finite_metrics <- r38_metrics_finite(ipcw, tdroc)
    usable <- isTRUE(validity$valid) && finite_metrics
    scientifically_qualified <- isTRUE(diagnostics$qualified) && usable
    list(
      method = r43_method_labels[["JMbayes2"]], completed = TRUE,
      usable_prediction = usable, qualified = scientifically_qualified,
      status = if (scientifically_qualified) "qualified" else if (usable) {
        "usable_fixed_budget_mcmc_nonqualified"
      } else "nonusable",
      failure_reason = paste(c(
        if (!isTRUE(diagnostics$qualified)) "MCMC_nonqualified",
        if (!isTRUE(validity$valid)) paste0("prediction_invalid:", validity$error),
        if (!finite_metrics) "nonfinite_metrics"
      ), collapse = ";"),
      elapsed_seconds = unname(proc.time()[["elapsed"]]) - started,
      lme_elapsed_seconds = unname(bundle$mixed_elapsed[["elapsed"]]),
      cox_elapsed_seconds = unname(bundle$event_elapsed[["elapsed"]]),
      jm_fit_elapsed_seconds = unname(bundle$elapsed[["elapsed"]]),
      prediction_elapsed_by_landmark =
        attr(prediction, "prediction_elapsed_seconds"),
      fit_control = control, prediction_control = prediction_control,
      package_version = bundle$version,
      mcmc_diagnostics = diagnostics,
      marker_center = bundle$marker_center,
      marker_scale = bundle$marker_scale,
      predictions = prediction, prediction_validity = validity,
      external_ipcw = ipcw, external_tdroc = tdroc
    )
  }, error = function(condition) {
    failure <- r38_method_failure(
      r43_method_labels[["JMbayes2"]], "fit_or_prediction", condition,
      unname(proc.time()[["elapsed"]]) - started
    )
    failure$usable_prediction <- FALSE
    failure$fit_control <- control
    failure$prediction_control <- prediction_control
    failure
  })
}

r43_run_method <- function(method_key, replication) {
  method_key <- match.arg(method_key, r43_protocol$methods)
  replication <- as.integer(replication)
  train <- r38_generate(
    r38_config(r43_protocol$prediction_n_train, "train", K = r43_protocol$K),
    r38_seed(replication, "train")
  )
  test <- r38_generate(
    r38_config(r43_protocol$prediction_n_test, "test", censor = TRUE,
               K = r43_protocol$K),
    r38_seed(replication, "test")
  )
  method <- switch(
    method_key,
    splineBJM = r38_run_spline_prediction(train, test),
    SLBJM = r43_run_slbjm_prediction(train, test),
    landmark_cox = r38_run_landmark_prediction(train, test),
    JMbayes2 = r43_run_jmbayes2_prediction(train, test, replication)
  )
  if (is.null(method$usable_prediction)) {
    method$usable_prediction <- isTRUE(method$qualified)
  }
  list(
    protocol = r43_protocol,
    truth = r38_truth_metadata("DT2"), truth_label = "DT2",
    replication = replication,
    fixed_denominator = r43_protocol$prediction_replications,
    method_key = method_key,
    train_seed = train$seed, test_seed = test$seed,
    pairing_signature_train = r38_pairing_signature(train),
    pairing_signature_test = r38_pairing_signature(test),
    n_train = nrow(train$subject), n_test = nrow(test$subject),
    censoring_fraction_train = mean(train$subject$evt == 0L),
    censoring_fraction_test = mean(test$subject$evt == 0L),
    method = method,
    finished_utc = format(Sys.time(), tz = "UTC", usetz = TRUE)
  )
}
