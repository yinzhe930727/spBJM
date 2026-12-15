## Exact one-marker compatibility adapter for the protected Shen--Li TP-EM
## implementation.  The protected source is left byte-for-byte unchanged.

r53_slbjm_external_vars <- function() {
  list(
    y = "y", multi_var = NULL, ID_var = "subject_id",
    time_var = "time", fup = "fup_time", surv_ind = "evt",
    baseline_vars = c("x1", "x2"), surv_vars = c("x1", "x2"),
    marker_baseline_interactions = FALSE
  )
}

r53_slbjm_internal_vars <- function() {
  value <- r53_slbjm_external_vars()
  value$multi_var <- ".slbjm_marker"
  value$marker_baseline_interactions <- TRUE
  value
}

r53_slbjm_one_marker_Z <- function(data_i, vars, model_spec) {
  external <- vars
  external$multi_var <- NULL
  external$marker_baseline_interactions <- FALSE
  .build_Z_full(data_i, external, model_spec)
}

r53_slbjm_one_marker_fit_object <- function(
    par, data, vars, est_paras, tau, design,
    re_spec = "RIS", cov_struct = "unstructured", rr_rank = 1L,
    grids, n_iter, converged, loglik_trace, mean_p_lts,
    diagnostics = list()) {
  markers <- design$markers
  if (length(markers) != 1L) {
    stop("The R53 compatibility adapter requires exactly one marker.")
  }
  marker <- markers[[1L]]
  external_vars <- vars
  marker_column <- external_vars$multi_var
  external_vars$multi_var <- NULL
  external_vars$marker_baseline_interactions <- FALSE
  external_data <- data.table::copy(data.table::as.data.table(data))
  if (!is.null(marker_column) && marker_column %in% names(external_data)) {
    external_data[, (marker_column) := NULL]
  }

  x_names <- colnames(.build_X_main(external_data, external_vars))
  re_names <- if (identical(re_spec, "RI")) {
    "(Intercept)"
  } else {
    c("(Intercept)", external_vars$time_var)
  }
  map_covariance <- function(value) {
    value <- as.matrix(value)
    if (!identical(dim(value), c(length(re_names), length(re_names)))) {
      stop("Unexpected one-marker random-effect covariance dimension.")
    }
    dimnames(value) <- list(re_names, re_names)
    value
  }
  map_death_beta <- function(event_time) {
    value <- stats::setNames(rep(0, length(x_names)), x_names)
    value[["(Intercept)"]] <-
      par$beta[[sprintf("%s::int", marker)]] +
      event_time * par$beta[[sprintf("%s::T", marker)]]
    value[[external_vars$time_var]] <-
      par$beta[[sprintf("%s::time", marker)]] +
      event_time * par$beta[[sprintf("%s::T_time", marker)]]
    for (name in design$main_vars[[marker]]) {
      if (name %in% x_names) {
        value[[name]] <- par$beta[[sprintf("%s::%s", marker, name)]]
      }
    }
    value
  }
  map_lts_beta <- function() {
    value <- stats::setNames(rep(0, length(x_names)), x_names)
    value[["(Intercept)"]] <- par$beta_e[[sprintf("%s::int", marker)]]
    value[[external_vars$time_var]] <-
      par$beta_e[[sprintf("%s::time", marker)]]
    for (name in design$lts_vars[[marker]]) {
      if (name %in% x_names) {
        value[[name]] <- par$beta_e[[sprintf("%s::%s", marker, name)]]
      }
    }
    value
  }

  beta_disp <- stats::setNames(
    log(sqrt(pmax(par$sigma2[[marker]], est_paras$ridge))),
    "(Intercept)"
  )
  beta_disp_e <- stats::setNames(
    log(sqrt(pmax(par$sigma2_e[[marker]], est_paras$ridge))),
    "(Intercept)"
  )
  omega <- map_covariance(par$Omega)
  omega_e <- map_covariance(par$Omega_e)

  fitted_models <- lapply(grids, function(event_time) {
    list(
      fup = event_time,
      re_used = cov_struct,
      fit = list(
        beta_cond = map_death_beta(event_time),
        beta_disp = beta_disp,
        Sigma = omega,
        model_spec = re_spec,
        outcome_levels = NULL
      )
    )
  })
  lts_fit <- list(
    fit = list(
      beta_cond = map_lts_beta(), beta_disp = beta_disp_e,
      Sigma = omega_e, model_spec = re_spec, outcome_levels = NULL
    ),
    model_spec = re_spec, tau = tau, vars = external_vars,
    est_paras = est_paras, n_survivors = NA_real_
  )
  class(lts_fit) <- "bjm_lts"

  value <- list(
    fitted_models = fitted_models, lts_object = lts_fit,
    option = "EM_TP", tau = tau, vars = external_vars,
    est_paras = est_paras,
    em = list(
      n_iter = n_iter, converged = converged,
      loglik_trace = loglik_trace,
      mean_p_lts_uncertain = mean_p_lts,
      beta = par$beta, beta_e = par$beta_e,
      Omega = omega, Omega_e = omega_e,
      sigma2 = par$sigma2, sigma2_e = par$sigma2_e,
      diagnostics = diagnostics, mean_type = design$mean_type,
      re_spec = re_spec, cov_struct = cov_struct, rr_rank = rr_rank,
      main_vars = design$main_vars, lts_vars = design$lts_vars,
      design_metadata = design$metadata,
      univariate_adapter = list(
        marker = marker,
        internal_marker_column = marker_column,
        mapping = "exact_one_marker_limit"
      )
    )
  )
  class(value) <- "bjm_fit"
  value
}

r53_slbjm_fit_tp_em_univariate <- function(
    data, est_paras, surv_object, tau, K = 10L, maxit = 500L,
    tol = 1e-4, re_spec = "RIS", cov_struct = "unstructured",
    convergence = "param", cache_static = TRUE, verbose = FALSE) {
  internal_data <- data.table::copy(data.table::as.data.table(data))
  internal_data[, .slbjm_marker := factor("marker1")]
  internal_vars <- r53_slbjm_internal_vars()

  engine_environment <- environment(bjm_fit_tp_em)
  original_Z <- get(".build_Z_full", envir = engine_environment)
  original_fit_object <- get(
    ".bjm_tp_em_fit_object", envir = engine_environment
  )
  assign(
    ".build_Z_full",
    function(data_i, vars, model_spec) {
      if (identical(vars$multi_var, ".slbjm_marker")) {
        return(r53_slbjm_one_marker_Z(data_i, vars, model_spec))
      }
      original_Z(data_i, vars, model_spec)
    },
    envir = engine_environment
  )
  assign(
    ".bjm_tp_em_fit_object", r53_slbjm_one_marker_fit_object,
    envir = engine_environment
  )
  on.exit({
    assign(".build_Z_full", original_Z, envir = engine_environment)
    assign(
      ".bjm_tp_em_fit_object", original_fit_object,
      envir = engine_environment
    )
  }, add = TRUE)

  bjm_fit_tp_em(
    data = internal_data, vars = internal_vars, est_paras = est_paras,
    surv_object = surv_object, tau = tau, K = K, maxit = maxit,
    tol = tol, re_spec = re_spec, cov_struct = cov_struct,
    convergence = convergence, cache_static = cache_static,
    mean_type = "parametric", verbose = verbose
  )
}

r53_slbjm_univariate_adapter_self_test <- function() {
  external <- r53_slbjm_external_vars()
  internal <- r53_slbjm_internal_vars()
  toy <- data.table::data.table(
    subject_id = rep(1:2, each = 3), time = rep(c(0, 1, 2), 2),
    y = seq_len(6) / 10, fup_time = rep(c(4, 5), each = 3),
    evt = rep(c(1L, 0L), each = 3), x1 = rep(c(-0.2, 0.3), each = 3),
    x2 = rep(c(0.4, -0.1), each = 3),
    .slbjm_marker = factor("marker1")
  )
  z_external <- .build_Z_full(toy, external, "RIS")
  z_adapter <- r53_slbjm_one_marker_Z(toy, internal, "RIS")
  x_external <- .build_X_main(toy, external)
  list(
    pass = identical(z_external, z_adapter) &&
      identical(colnames(z_adapter), c("(Intercept)", "time")) &&
      identical(
        colnames(x_external), c("(Intercept)", "time", "x1", "x2")
      ),
    z_max_abs_difference = max(abs(z_external - z_adapter)),
    z_columns = colnames(z_adapter), x_columns = colnames(x_external)
  )
}
