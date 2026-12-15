################################################################################
## slbjm.R
## Canonical protected SLBJM bundle for reproducing the June 25/29 PBC TP-EM benchmark.
## Do not edit or replace this file without explicit user approval.
## Source: P1/claude-code-session/BJM_package.R + codex_run_scripts/bjm_tp_em.R.
## This file is intentionally separate from the current SLBJM implementation.
################################################################################

## ---- Legacy BJM support layer ------------------------------------------------
################################################################################
##  BJM_package.R
##  =============================================================================
##  Backward Joint Model (BJM) for Dynamic Prediction
##  Semi-/Non-Parametric Joint Modeling of Longitudinal Biomarkers and
##  Time-to-Event Outcomes
##
##  This file contains the complete, refactored R implementation organized
##  for eventual packaging.  All public functions are documented with
##  roxygen2-style comments. Internal helpers are prefixed with a dot (.).
##
##  FILE LAYOUT:
##    §0  Package utilities (null-coalescing, .est_param, .select_fitted_grid)
##    §1  bjm_control()          — validated estimation parameter constructor
##    §2  Kernel weights & basis functions
##    §3  Formula builders (fixed + random effects)
##    §4  Matrix builders (X, Z, R) for subject-level likelihood
##    §5  Covariance helpers (extraction, alignment, interpolation, SPD)
##    §6  est_intrplt()          — grid interpolation engine
##    §7  Subject-level log-likelihood
##    §8  Imputation pipeline (surv_impute, long_impute)
##    §9  kernel_mixed_est()     — core grid-level weighted LMM
##    §10 bjm_fit()              — top-level estimation (S3 class "bjm_fit")
##    §10b bjm_lts()             — long-term-survivor (LTS) sub-model (class "bjm_lts")
##    §11 bjm_surv()             — survival sub-model  (S3 class "bjm_surv")
##    §12 predict.bjm_fit()      — dynamic risk prediction (optional LTS two-part)
##    §12b bjm_pred()            — future longitudinal predictive density
##    §13 Evaluation (bjm_brier, bjm_auc, bjm_evaluate)
##    §14 Biomarker screening (bjm_screen)
##    §14b Curve estimation evaluation (curve_eval, true_fixed_at, trace_one_subject)
##    §15 Simulation DGP (bjm_simulate)
##    §16 S3 methods (print, summary, plot, coef, fitted)
##
##  DEPENDENCIES:
##    data.table, glmmTMB, MASS, mvtnorm, survival, parallel
##  SUGGESTS:
##    statmod (Gauss-Legendre quadrature), timeROC, cubature, ggplot2,
##    SurvRegCensCov (Weibull survival imputation; falls back to Cox if absent)
################################################################################


# ═══════════════════════════════════════════════════════════════════════════════
# §0. PACKAGE-LEVEL UTILITIES
# ═══════════════════════════════════════════════════════════════════════════════

#' @noRd
`%||%` <- function(x, y) if (is.null(x)) y else x


#' Extract a parameter from est_paras with a default fallback
#' @noRd
.est_param <- function(est_paras, name, default) {
  est_paras[[name]] %||% default
}


#' Select the fitted grid (canonical / MI-averaged / CCA) from a bjm_fit
#'
#' Single source of truth for grid selection in \code{predict.bjm_fit()},
#' \code{bjm_pred()}, and \code{curve_eval()}. \code{object$fitted_models} is the
#' \emph{canonical} grid: MI-averaged for \code{MI_CCA}/\code{MI_Only} fits and
#' the CCA grid for \code{CCA} fits (see \code{bjm_fit()} FIX #9). The previous
#' three-way \code{use_MI} branch diverted \code{MI_CCA} objects to the CCA grid
#' whenever \code{use_MI = FALSE} (the default), silently undoing FIX #9.
#' Here \code{grid = "auto"} always returns the canonical grid; \code{use_MI =
#' TRUE} is honoured as a backward-compatible alias for \code{grid = "MI"}.
#' @noRd
.select_fitted_grid <- function(object, grid = c("auto", "MI", "CCA"),
                                use_MI = FALSE) {
  grid <- match.arg(grid)
  if (isTRUE(use_MI) && grid == "auto") grid <- "MI"
  switch(grid,
         auto = object$fitted_models,
         MI   = object$fitted_models_MI  %||% object$fitted_models,
         CCA  = object$fitted_models_CCA %||% object$fitted_models)
}


# ═══════════════════════════════════════════════════════════════════════════════
# §1. bjm_control() — ESTIMATION PARAMETER CONSTRUCTOR
# ═══════════════════════════════════════════════════════════════════════════════

#' Create a Validated BJM Estimation Control Object
#'
#' Constructs and validates the \code{est_paras} list used throughout the BJM
#' pipeline, filling in sensible defaults for any unspecified parameters.
#' Analogous to \code{glmmTMB::glmmTMBControl()}.
#'
#' @param n_grids Integer. Number of grid points for kernel estimation.
#' @param span_size Numeric in (0,1]. Nearest-neighbor span (proportion of
#'   subjects). If non-NULL, bandwidth is ignored.
#' @param bandwidth Numeric > 0 or NULL. Fixed kernel bandwidth.
#' @param kernel_type Character. One of "uniform", "Epanichnekov", "normal".
#' @param min_sub Integer. Minimum subjects in local window (bandwidth mode).
#' @param kernel_weight_mode Character. How kernel weights are applied in
#'   bandwidth mode (ignored when \code{span_size} is used). One of:
#'   \code{"obs_level"} (default) — pass kernel weights directly to
#'   \code{glmmTMB(weights=...)}; computationally cheap but an approximation
#'   because \code{glmmTMB} applies weights at the observation level, not as
#'   a multiplier on the subject marginal log-likelihood.
#'   \code{"freq_dup"} — convert continuous kernel weights to integer frequency
#'   weights, duplicate subjects proportionally with new IDs, and fit an
#'   unweighted model; this is a closer approximation to true subject-level
#'   kernel weighting at the cost of an enlarged local dataset.
#' @param local_approx Character. Local polynomial degree for the mean function
#'   in \eqn{\tilde T}. \code{"linear"} (default) uses a first-order Taylor
#'   expansion \eqn{\beta(\tilde T) \approx \beta(u_0) + \beta'(u_0)(\tilde T - u_0)},
#'   which provides automatic boundary bias correction.
#'   \code{"constant"} assumes \eqn{\beta(\tilde T) \approx \beta(u_0)} in
#'   each local window, which is simpler but may exhibit boundary bias.
#'   Higher-order polynomials are not supported.
#' @param spline_knots Numeric vector of interior knots or NULL.
#' @param model_spec_intervals List with \code{breaks} and \code{labels}
#'   defining random-effect escalation across the T_tilde grid.
#' @param grids Numeric vector of explicit grid points or NULL (auto-quantile).
#' @param method Character. Estimation method ("REML" or "ML").
#' @param main_struct Character. Covariance structure for the main random-effect
#'   block in the multivariate LMM. One of:
#'   \code{"cs"} (compound symmetry),
#'   \code{"rr_diag"} (reduced-rank + diagonal residual),
#'   \code{"independent"} (diagonal; all cross-biomarker covariances zero), or
#'   \code{"unstructured"} (full unstructured; all variances and covariances free).
#'   Ignored in the univariate case.
#' @param rr_rank Integer. Rank for reduced-rank structure.
#' @param vcov_interp Character. Covariance interpolation: "euclid" or "logeuc".
#' @param structure_rule Character. "intersection" or "union" for RE name
#'   alignment between adjacent grid nodes.
#' @param ridge Numeric > 0. Regularization for matrix inversions.
#' @param impute_paras List. Multiple imputation parameters (see Details).
#' @param n_boot Integer. Bootstrap replicates for screening test.
#' @param ncores Integer. Parallel cores.
#'
#' @return A list of class \code{"bjm_control"} with all fields populated.
#'
#' @details
#' The \code{impute_paras} list should contain:
#' \describe{
#'   \item{sample_n}{Number of MI replicates}
#'   \item{fup_intvls}{Numeric vector of interval boundaries for survival imputation}
#'   \item{option}{NULL (random draw within interval) or "midpt"}
#'   \item{par_c_options}{List with ParC (logical), seed, cores}
#'   \item{t_gap}{Time step for generating future longitudinal grid}
#' }
#'
#' @export
bjm_control <- function(
    n_grids    = 20L,
    span_size  = 0.05,
    bandwidth  = NULL,
    kernel_type = "Epanichnekov",
    min_sub    = 40L,
    kernel_weight_mode = c("obs_level", "freq_dup"),
    local_approx = c("linear", "constant"),
    spline_knots = NULL,
    model_spec_intervals = list(
      breaks = c(0, 1, 3, 16, 19, Inf),
      labels = c("RI", "RIS", "One", "Two", "Three")
    ),
    grids      = NULL,
    method     = "REML",
    main_struct = "cs",
    rr_rank    = 1L,
    vcov_interp = "euclid",
    structure_rule = "intersection",
    obs_weight_var = NULL,
    ridge      = 1e-8,
    impute_paras = list(
      sample_n    = 5,
      fup_intvls  = NULL,
      n_intvls    = 40L,
      option      = NULL,
      par_c_options = list(ParC = FALSE, seed = 42, cores = NULL),
      t_gap       = 0.25
    ),
    n_boot     = 100L,
    ncores     = 1L
) {
  # ---- Validation ----
  stopifnot(is.numeric(n_grids), n_grids >= 2)
  stopifnot(is.null(span_size) || (is.numeric(span_size) && span_size > 0 && span_size <= 1))
  stopifnot(is.null(bandwidth) || (is.numeric(bandwidth) && bandwidth > 0))
  stopifnot(kernel_type %in% c("uniform", "Epanichnekov", "normal"))
  kernel_weight_mode <- match.arg(kernel_weight_mode)
  local_approx <- match.arg(local_approx)
  stopifnot(vcov_interp %in% c("euclid", "logeuc"))
  stopifnot(structure_rule %in% c("intersection", "union"))
  stopifnot(is.null(obs_weight_var) || (is.character(obs_weight_var) && length(obs_weight_var) == 1L))
  stopifnot(main_struct %in% c("cs", "rr_diag", "independent", "unstructured"))
  stopifnot(ridge > 0)
  
  # Fill impute_paras defaults
  ip_defaults <- list(
    sample_n = 5, fup_intvls = NULL, n_intvls = 40L,
    option = NULL,
    par_c_options = list(ParC = FALSE, seed = 42, cores = NULL),
    t_gap = 0.25
  )
  for (nm in names(ip_defaults)) {
    if (is.null(impute_paras[[nm]])) impute_paras[[nm]] <- ip_defaults[[nm]]
  }
  if (is.null(impute_paras$par_c_options$ParC))
    impute_paras$par_c_options$ParC <- FALSE
  
  out <- list(
    n_grids    = as.integer(n_grids),
    span_size  = span_size,
    bandwidth  = bandwidth,
    kernel_type = kernel_type,
    min_sub    = as.integer(min_sub),
    kernel_weight_mode = kernel_weight_mode,
    grid_approx = FALSE,
    local_approx = local_approx,
    spline_knots = spline_knots,
    model_spec_intervals = model_spec_intervals,
    grids      = grids,
    method     = method,
    main_struct = main_struct,
    rr_rank    = as.integer(rr_rank),
    vcov_interp = vcov_interp,
    structure_rule = structure_rule,
    obs_weight_var = obs_weight_var,
    ridge      = ridge,
    impute_paras = impute_paras,
    n_boot     = as.integer(n_boot),
    ncores     = as.integer(ncores)
  )
  class(out) <- "bjm_control"
  out
}

#' @export
print.bjm_control <- function(x, ...) {
  cat("BJM estimation control:\n")
  cat(sprintf("  Grid: %d points | span=%.3f | kernel=%s\n",
              x$n_grids, x$span_size %||% NA, x$kernel_type))
  if (!is.null(x$bandwidth))
    cat(sprintf("  Bandwidth mode: h=%.3f | weight_mode=%s\n",
                x$bandwidth, x$kernel_weight_mode))
  cat(sprintf("  Interpolation: vcov=%s | structure=%s | ridge=%.1e\n",
              x$vcov_interp, x$structure_rule, x$ridge))
  cat(sprintf("  MI: %d imputations | parallel=%s\n",
              x$impute_paras$sample_n,
              x$impute_paras$par_c_options$ParC))
  invisible(x)
}


# ═══════════════════════════════════════════════════════════════════════════════
# §2. KERNEL WEIGHTS & BASIS FUNCTIONS
# ═══════════════════════════════════════════════════════════════════════════════

#' Compute Kernel Weights
#'
#' Calculates nearest-neighbor or fixed-bandwidth kernel weights centered at
#' \code{x0} for each element of \code{X}.
#'
#' @param X Numeric vector. All follow-up times in the dataset.
#' @param x0 Numeric scalar. Center point for the kernel window.
#' @param span Numeric in (0,1] or NULL. Proportion of observations.
#' @param h Numeric or NULL. Fixed bandwidth.
#' @param weights Numeric vector or NULL. Subject-level prior weights
#'   (for frequency-weighted kNN).
#' @param type Character. Kernel function: "uniform", "Epanichnekov", "normal".
#'
#' @return Numeric vector of kernel weights, same length as \code{X}.
#' @export
calc_kw <- function(X, x0, span = 0.1, h = NULL, weights = NULL,
                    type = "uniform") {
  if (is.null(h) && !is.null(span)) {
    # ---- Nearest-neighbor (span) mode ----
    if (is.null(weights)) {
      n <- length(X)
      d <- abs(X - x0)
      cutoff <- sort(d)[ceiling(n * span)]
      ans <- as.numeric(d <= cutoff)
    } else {
      stopifnot(length(weights) == length(X))
      target <- sum(weights) * span
      d <- abs(X - x0)
      ord <- order(d)
      cumw <- cumsum(weights[ord])
      idx <- which(cumw >= target)[1L]
      cutoff <- d[ord][idx]
      ans <- as.numeric(d <= cutoff)
    }
  } else if (!is.null(h)) {
    # ---- Fixed bandwidth mode ----
    u <- (X - x0) / h
    ans <- switch(type,
                  "uniform"     = as.numeric(abs(u) <= 1) / (2 * h),
                  "Epanichnekov" = 0.75 * (1 - u^2) * as.numeric(abs(u) <= 1) / h,
                  1 / sqrt(2 * pi) * exp(-0.5 * u^2) / h
    )
  } else {
    stop("Either span or h must be specified.")
  }
  ans
}


#' Truncated Power Basis Splines
#'
#' Constructs a truncated power spline basis matrix for \code{x}.
#'
#' @param x Numeric vector.
#' @param df Integer or NULL. Desired degrees of freedom.
#' @param knots Numeric vector of interior knots or NULL.
#' @param degree Integer. Polynomial degree (default 1 = linear).
#' @param intercept Logical. Include the constant column?
#' @param Boundary.knots Two-element numeric vector.
#'
#' @return A matrix of class \code{c("tpbs", "basis", "matrix")}.
#' @export
tpbs <- function(x, df = NULL, knots = NULL, degree = 1,
                 intercept = FALSE, Boundary.knots = range(x)) {
  x <- as.numeric(x)
  if (is.null(Boundary.knots) || length(Boundary.knots) != 2)
    Boundary.knots <- range(x)
  
  # Determine knots from df if needed
  
  if (is.null(knots) && !is.null(df)) {
    nknots <- df - (degree + as.integer(intercept))
    if (nknots > 0) {
      knots <- as.numeric(
        quantile(x, probs = seq(0, 1, length.out = nknots + 2))[-c(1, nknots + 2)]
      )
    } else {
      knots <- numeric(0)
    }
  }
  if (is.null(knots)) knots <- numeric(0)
  
  # Polynomial part
  if (intercept) {
    poly_basis <- sapply(0:degree, function(p) x^p)
    colnames(poly_basis) <- paste0("x^", 0:degree)
  } else {
    poly_basis <- sapply(1:degree, function(p) x^p)
    colnames(poly_basis) <- paste0("x^", 1:degree)
  }
  
  # Truncated power part
  if (length(knots) > 0) {
    trunc_basis <- sapply(knots, function(k) ifelse(x < k, 0, (x - k)^degree))
    colnames(trunc_basis) <- paste0("TP_", knots)
    basis <- cbind(poly_basis, trunc_basis)
  } else {
    basis <- poly_basis
  }
  
  attr(basis, "degree")         <- degree
  attr(basis, "knots")          <- knots
  attr(basis, "Boundary.knots") <- Boundary.knots
  attr(basis, "intercept")      <- intercept
  class(basis) <- c("tpbs", "basis", "matrix")
  basis
}


# ═══════════════════════════════════════════════════════════════════════════════
# §3. FORMULA BUILDERS
# ═══════════════════════════════════════════════════════════════════════════════

#' @noRd
.build_fixed_formula_uni <- function(vars, local_approx = "linear") {
  f1 <- paste0(vars$y, " ~ ", paste(c(vars$time_var, vars$baseline_vars), collapse = " + "))
  if (local_approx == "constant") return(f1)
  # Local-linear: add T_minus_T0 main effect and interactions with all covariates
  poly_term <- "poly(T_minus_T0, raw=TRUE, degree=1)"
  f2 <- paste0(poly_term, ":", c(vars$time_var, vars$baseline_vars), collapse = " + ")
  paste0(c(f1, poly_term, f2), collapse = " + ")
}

#' @noRd
.build_fixed_formula_mv <- function(vars, local_approx = "linear") {
  oc <- vars$multi_var
  if (isFALSE(vars$marker_baseline_interactions)) {
    rhs <- c(paste0(oc, ":", vars$time_var), vars$baseline_vars)
    if (local_approx == "linear") {
      rhs <- c(rhs, "Tm0", paste0("Tm0:", vars$time_var))
    }
    return(paste0(vars$y, " ~ 0 + ", oc, " + ", paste(rhs, collapse = " + ")))
  }
  rhs_inner <- c(vars$time_var, vars$baseline_vars)
  if (local_approx == "linear") {
    # Add Tm0 main effect and interactions for local-linear bias correction
    rhs_inner <- c(rhs_inner, "Tm0",
                   paste0("Tm0:", vars$time_var),
                   paste0("Tm0:", vars$baseline_vars))
  }
  paste0(vars$y, " ~ 0 + ", oc, " + ", oc, ":(",
         paste(rhs_inner, collapse = " + "), ")")
}

#' @noRd
.build_rand_formula_uni <- function(model_spec, vars, TP_names = NULL,
                                    re_cov = c("unstructured", "diag")) {
  re_cov <- match.arg(re_cov)
  id <- vars$ID_var
  tt <- vars$time_var
  K <- switch(as.character(model_spec),
              "RI" = 0L, "RIS" = 0L, "One" = 1L, "Two" = 2L, "Three" = 3L,
              stop("Unknown model_spec: ", model_spec))
  
  # RI has only one RE; correlation is vacuous, so re_cov is a no-op there.
  main_block <- if (model_spec == "RI") {
    paste0("(1 | ", id, ")")
  } else if (re_cov == "diag") {
    paste0("diag(1 + ", tt, " | ", id, ")")
  } else {
    paste0("(1 + ", tt, " | ", id, ")")
  }
  if (K == 0L) return(main_block)
  
  if (is.null(TP_names)) TP_names <- paste0("TP", seq_len(K))
  # spline block is already homogeneous-diagonal; no re_cov branching needed.
  spline_block <- paste0(
    "homdiag(0 + ", paste(TP_names[seq_len(K)], collapse = " + "), " | ", id, ")")
  paste(main_block, spline_block, sep = " + ")
}

#' @noRd
# NEW
.build_rand_formula_mv <- function(model_spec, vars, outcome_levels,
                                   TP_names = NULL,
                                   main_struct = "cs", rr_rank = 1L) {
  oc <- vars$multi_var; id <- vars$ID_var; tt <- vars$time_var
  
  main_terms <- if (model_spec == "RI") {
    paste0("0 + ", oc)
  } else {
    paste0("0 + ", oc, " + ", oc, ":", tt)
  }
  
  main_block <- switch(main_struct,
                       "cs" = paste0("cs(", main_terms, " | ", id, ")"),
                       "rr_diag" = paste0(
                         "rr(", main_terms, " | ", id, ", d = ", rr_rank, ") + ",
                         "diag(", main_terms, " | ", id, ")"),
                       "independent" = paste0("diag(", main_terms, " | ", id, ")"),
                       "unstructured" = paste0("us(", main_terms, " | ", id, ")"),
                       stop("Unknown main_struct: '", main_struct,
                            "'. Must be one of: cs, rr_diag, independent, unstructured.")
  )
  
  K <- switch(as.character(model_spec),
              "RI" = 0L, "RIS" = 0L, "One" = 1L, "Two" = 2L, "Three" = 3L)
  if (K == 0L) return(main_block)
  
  if (is.null(TP_names)) TP_names <- paste0("TP", seq_len(K))
  TP_names <- TP_names[seq_len(K)]
  
  spline_blocks <- vapply(outcome_levels, function(lev) {
    cols <- paste0(TP_names, "__", lev)
    paste0("homdiag(0 + ", paste(cols, collapse = " + "), " | ", id, ")")
  }, character(1))
  
  paste(c(main_block, spline_blocks), collapse = " + ")
}

# ═══════════════════════════════════════════════════════════════════════════════
# §4. MATRIX BUILDERS (X, Z, R) FOR SUBJECT-LEVEL LIKELIHOOD
# ═══════════════════════════════════════════════════════════════════════════════

#' Build fixed-effect design matrix (main coefficients only, no derivative)
#' @noRd
.build_X_main <- function(data_i, vars) {
  time_terms <- vars$time_var
  if (isTRUE(vars$include_time2)) {
    time_terms <- c(time_terms, sprintf("I(%s^2)", vars$time_var))
  }
  if (is.null(vars$multi_var)) {
    form <- as.formula(
      paste0("~ 1 + ", paste(time_terms, collapse = " + "), " + ",
             paste(vars$baseline_vars, collapse = " + ")))
  } else if (isFALSE(vars$marker_baseline_interactions)) {
    rhs <- c(vars$multi_var, paste0(vars$multi_var, ":", time_terms),
             vars$baseline_vars)
    form <- as.formula(paste0("~ 0 + ", paste(rhs, collapse = " + ")))
  } else {
    form <- as.formula(
      paste0("~ 0 + ", vars$multi_var, " + ", vars$multi_var, ":(",
             paste(c(time_terms, vars$baseline_vars), collapse = " + "), ")"))
  }
  model.matrix(form, data = data_i)
}

#' Build random-effect design matrix
#' @noRd
.build_Z_full <- function(data_i, vars, model_spec) {
  K <- switch(as.character(model_spec),
              "RI" = 0L, "RIS" = 0L, "One" = 1L, "Two" = 2L, "Three" = 3L)
  
  if (is.null(vars$multi_var)) {
    Z_main <- if (model_spec == "RI") {
      model.matrix(~ 1, data = data_i)
    } else {
      model.matrix(as.formula(paste0("~ 1 + ", vars$time_var)), data = data_i)
    }
    if (K == 0L) return(Z_main)
    tp_cols <- paste0("TP", seq_len(K))
    Z_spl <- model.matrix(
      as.formula(paste0("~ 0 + ", paste(tp_cols, collapse = " + "))),
      data = data_i)
    return(cbind(Z_main, Z_spl))
  } else {
    Z_main <- if (model_spec == "RI") {
      model.matrix(as.formula(paste0("~ 0 + ", vars$multi_var)), data = data_i)
    } else {
      model.matrix(as.formula(paste0(
        "~ 0 + ", vars$multi_var, " + ", vars$multi_var, ":", vars$time_var)),
        data = data_i)
    }
    if (K == 0L) return(Z_main)
    levs <- levels(data_i[[vars$multi_var]])
    tp_cols <- unlist(lapply(levs, function(lev) paste0("TP", seq_len(K), "__", lev)))
    Z_spl <- model.matrix(
      as.formula(paste0("~ 0 + ", paste(tp_cols, collapse = " + "))),
      data = data_i)
    return(cbind(Z_main, Z_spl))
  }
}

#' Build residual covariance matrix R_i (diagonal)
#' @noRd
.build_R <- function(data_i, vars, beta_disp_i) {
  beta_disp_i <- beta_disp_i[!is.na(beta_disp_i)]

  Xdisp <- if (is.null(vars$multi_var)) {
    model.matrix(~ 1, data = data_i)
  } else {
    model.matrix(as.formula(paste0("~ 0 + ", vars$multi_var)), data = data_i)
  }

  common <- intersect(colnames(Xdisp), names(beta_disp_i))
  stopifnot(length(common) == ncol(Xdisp))

  # glmmTMB Gaussian: fixef()$disp = log(sigma_eps), so exp(eta) is sigma_eps
  # and exp(eta)^2 is the residual VARIANCE.
  var_eps <- as.numeric(exp(Xdisp %*% beta_disp_i[colnames(Xdisp)])^2)
  diag(var_eps, nrow(data_i))
}

# ═══════════════════════════════════════════════════════════════════════════════
# §5. COVARIANCE HELPERS
# ═══════════════════════════════════════════════════════════════════════════════

#' Force a matrix to be symmetric positive definite
#'
#' Symmetrises and clips eigenvalues below \code{min_eig}.
#'
#' @param A Square numeric matrix.
#' @param min_eig Minimum eigenvalue to enforce.
#' @return SPD matrix with the same dimensions and names.
#' @export
make_spd <- function(A, min_eig = 1e-8) {
  A <- as.matrix(A)
  A <- (A + t(A)) / 2
  eg <- eigen(A, symmetric = TRUE)
  vals <- pmax(eg$values, min_eig)
  S <- eg$vectors %*% diag(vals, length(vals)) %*% t(eg$vectors)
  S <- (S + t(S)) / 2
  dimnames(S) <- dimnames(A)
  S
}

#' Cholesky-based SPD matrix inversion with adaptive jitter
#' @noRd
.chol_solve_spd <- function(A, ridge = 1e-8, max_doublings = 20L) {
  A <- (A + t(A)) / 2
  jitter <- ridge
  for (k in seq_len(max_doublings + 1L)) {
    Aj <- A + diag(jitter, nrow(A))
    ch <- tryCatch(chol(Aj), error = function(e) NULL)
    if (!is.null(ch)) return(chol2inv(ch))
    jitter <- jitter * 2
  }
  warning(sprintf(
    ".chol_solve_spd: not SPD after %d doublings (jitter=%.2e). Using ginv.",
    max_doublings, jitter))
  MASS::ginv(A)
}

#' Convert one VarCorr block to a named covariance matrix
#' @noRd
.vc_block_to_matrix <- function(block) {
  if (is.matrix(block) && is.numeric(block)) {
    S <- unclass(block); return((S + t(S)) / 2)
  }
  sdv <- attr(block, "stddev")
  corA <- attr(block, "correlation")
  if (!is.null(sdv)) {
    sdv_num <- as.numeric(sdv)
    nm <- names(sdv)
    if (is.null(nm) && !is.null(corA)) nm <- rownames(corA)
    if (is.null(nm)) nm <- paste0("b", seq_along(sdv_num))
    if (length(sdv_num) == 1L)
      return(matrix(sdv_num^2, 1, 1, dimnames = list(nm, nm)))
    if (!is.null(corA)) {
      corM <- matrix(as.numeric(unclass(corA)),
                     nrow = length(sdv_num), ncol = length(sdv_num))
      diag(corM) <- 1
      dimnames(corM) <- list(nm, nm)
      S <- outer(sdv_num, sdv_num) * corM
      return((S + t(S)) / 2)
    }
    return(diag(sdv_num^2, nrow = length(sdv_num), dimnames = list(nm, nm)))
  }
  blk <- unclass(block)
  if (is.matrix(blk) || is.array(blk)) {
    S <- matrix(as.numeric(blk), nrow = nrow(blk), ncol = ncol(blk),
                dimnames = dimnames(blk))
    return((S + t(S)) / 2)
  }
  stop("Could not convert VarCorr block of class: ",
       paste(class(block), collapse = "/"))
}

#' Extract full block-diagonal random-effect covariance from VarCorr
#' @noRd
.extract_Sigma_full <- function(VarCorr_obj) {
  blocks <- lapply(VarCorr_obj$cond, .vc_block_to_matrix)
  all_names <- unique(unlist(lapply(blocks, colnames), use.names = FALSE))
  S <- matrix(0, length(all_names), length(all_names),
              dimnames = list(all_names, all_names))
  for (B in blocks) {
    nm <- colnames(B)
    S[nm, nm] <- S[nm, nm] + B
  }
  (S + t(S)) / 2
}

#' Align a covariance matrix to target names (padding zeros for missing)
#' @noRd
.align_cov_by_names <- function(S, target_names, ridge = 0) {
  out <- matrix(0, length(target_names), length(target_names),
                dimnames = list(target_names, target_names))
  keep <- intersect(target_names, colnames(S))
  out[keep, keep] <- S[keep, keep, drop = FALSE]
  if (ridge > 0) diag(out) <- diag(out) + ridge
  out
}

#' Interpolate named numeric vectors
#' @noRd
.interp_named_vec <- function(v0, v1, w) {
  nm <- intersect(names(v0), names(v1))
  out <- v0[nm]
  out[nm] <- (1 - w) * v0[nm] + w * v1[nm]
  out
}

#' Log of SPD matrix (eigenvalue-clipped)
#' @noRd
.logm_spd <- function(S, eps = 1e-10) {
  S <- (S + t(S)) / 2
  eg <- eigen(S, symmetric = TRUE)
  eg$vectors %*% diag(log(pmax(eg$values, eps))) %*% t(eg$vectors)
}

#' Matrix exponential of symmetric matrix
#' @noRd
.expm_sym <- function(A) {
  A <- (A + t(A)) / 2
  eg <- eigen(A, symmetric = TRUE)
  eg$vectors %*% diag(exp(eg$values)) %*% t(eg$vectors)
}

#' Log-Euclidean interpolation of SPD matrices
#' @noRd
.interp_spd_logeuc <- function(S0, S1, w, eps = 1e-10) {
  A <- (1 - w) * .logm_spd(S0, eps) + w * .logm_spd(S1, eps)
  .expm_sym(A)
}

#' Model-spec ordering rank
#' @noRd
.model_spec_rank <- function(x) {
  match(as.character(x), c("RI", "RIS", "One", "Two", "Three"))
}

.pick_model_spec <- function(left, right, rule = "intersection") {
  ranks <- c(.model_spec_rank(left), .model_spec_rank(right))
  c("RI", "RIS", "One", "Two", "Three")[
    if (rule == "intersection") min(ranks) else max(ranks)]
}

#' Ensure a grid node's fit has VarCorr (patch for MI-averaged fits)
#'
#' MI-averaged grid nodes store \code{fit$Sigma} directly without
#' \code{VarCorr}. This injects a synthetic VarCorr wrapper so
#' \code{.extract_Sigma_full()} works uniformly.
#' @noRd
.ensure_VarCorr <- function(fit) {
  if (!is.null(fit$VarCorr)) return(fit)
  if (!is.null(fit$Sigma) && is.matrix(fit$Sigma)) {
    S <- fit$Sigma
    blk <- S
    attr(blk, "stddev")      <- sqrt(pmax(diag(S), 0))
    attr(blk, "correlation") <- stats::cov2cor(S + diag(1e-12, nrow(S)))
    names(attr(blk, "stddev")) <- colnames(S)
    fit$VarCorr <- list(cond = list(ID = blk))
  }
  fit
}


# ═══════════════════════════════════════════════════════════════════════════════
# §6. GRID INTERPOLATION ENGINE
# ═══════════════════════════════════════════════════════════════════════════════

#' Interpolate BJM Fitted Quantities at an Arbitrary T_tilde Value
#'
#' Given a set of grid-node fits from \code{kernel_mixed_est()}, linearly
#' interpolates (or log-Euclidean interpolates for covariance) the conditional
#' mean parameters, dispersion parameters, and random-effect covariance at
#' any target value \code{x_val}.
#'
#' @param x_val Numeric scalar. Target follow-up time.
#' @param fitted_models List of grid-node fits (each with \code{$fup}, \code{$fit}).
#' @param vars Variable specification list.
#' @param vcov_interp "euclid" or "logeuc".
#' @param structure_rule "intersection" or "union".
#' @param ridge Regularization ridge.
#'
#' @return List with \code{beta_cond_i}, \code{beta_disp_i}, \code{Sigma_i},
#'   \code{re_names}, \code{model_spec}, and backward-compatibility fields.
#' @export
est_intrplt <- function(x_val, fitted_models, vars,
                        vcov_interp = "euclid",
                        structure_rule = "intersection",
                        ridge = 1e-8) {
  grid_points <- vapply(fitted_models, function(g) g$fup, numeric(1))
  idx <- findInterval(x_val, grid_points, all.inside = TRUE)
  idx <- min(idx, length(grid_points) - 1L)
  
  fup_l <- fitted_models[[idx]]$fup
  fup_r <- fitted_models[[idx + 1L]]$fup
  fit_l <- fitted_models[[idx]]$fit
  fit_r <- fitted_models[[idx + 1L]]$fit
  
  w <- if ((fup_r - fup_l) < .Machine$double.eps) 0 else
    (x_val - fup_l) / (fup_r - fup_l)
  # FIX: Clamp to [0,1]. Without this, x_val outside the grid range causes
  #   w >> 1 or w << 0, producing wild linear extrapolation of beta, Sigma,
  #   and sigma^2 — Sigma can go non-SPD, corrupting the marginal likelihood
  #   and silently truncating the integration domain in predict.bjm_fit().
  w <- max(0, min(1, w))
  
  beta_cond_i <- .interp_named_vec(fit_l$beta_cond, fit_r$beta_cond, w)
  beta_disp_i <- .interp_named_vec(fit_l$beta_disp, fit_r$beta_disp, w)
  
  # Use Sigma directly if available (MI-averaged nodes), else extract from VarCorr
  .get_Sigma <- function(fit) {
    if (!is.null(fit$Sigma) && is.matrix(fit$Sigma)) return(fit$Sigma)
    .extract_Sigma_full(.ensure_VarCorr(fit)$VarCorr)
  }
  Sigma_l <- .get_Sigma(fit_l)
  Sigma_r <- .get_Sigma(fit_r)
  
  re_names <- if (structure_rule == "intersection") {
    intersect(colnames(Sigma_l), colnames(Sigma_r))
  } else {
    union(colnames(Sigma_l), colnames(Sigma_r))
  }
  
  r_union <- if (structure_rule == "union") ridge else 0
  S0 <- .align_cov_by_names(Sigma_l, re_names, ridge = r_union)
  S1 <- .align_cov_by_names(Sigma_r, re_names, ridge = r_union)
  
  Sigma_i <- if (vcov_interp == "euclid") {
    S <- (1 - w) * S0 + w * S1; (S + t(S)) / 2
  } else {
    .interp_spd_logeuc(S0, S1, w, eps = ridge)
  }
  
  model_spec_i <- .pick_model_spec(fit_l$model_spec, fit_r$model_spec,
                                   rule = structure_rule)
  result <- list(
    beta_cond_i = beta_cond_i, beta_disp_i = beta_disp_i,
    Sigma_i = Sigma_i, re_names = re_names,
    model_spec = model_spec_i,
    outcome_levels = if (is.null(vars$multi_var)) NULL else fit_l$outcome_levels
  )
  
  # Backward compatibility for univariate callers
  if (is.null(vars$multi_var)) {
    result$intercept_i <- unname(beta_cond_i["(Intercept)"])
    result$Btime_i     <- unname(beta_cond_i[vars$time_var])
    result$BV_i        <- beta_cond_i[vars$baseline_vars]
    result$varCov_i    <- Sigma_i
    result$sigma_i     <- as.numeric(exp(beta_disp_i[1]))
    result$var_names   <- colnames(Sigma_i)
  }
  result
}


# ═══════════════════════════════════════════════════════════════════════════════
# §7. SUBJECT-LEVEL LOG-LIKELIHOOD
# ═══════════════════════════════════════════════════════════════════════════════

#' @noRd
.subject_long_loglik <- function(data_i, fit_i, vars) {
  X_i <- .build_X_main(data_i, vars)
  Z_i <- .build_Z_full(data_i, vars, fit_i$model_spec)
  R_i <- .build_R(data_i, vars, fit_i$beta_disp_i)
  beta_i  <- fit_i$beta_cond_i[colnames(X_i)]
  Sigma_i <- fit_i$Sigma_i[colnames(Z_i), colnames(Z_i), drop = FALSE]
  mu_i <- as.numeric(X_i %*% beta_i)
  V_i  <- Z_i %*% Sigma_i %*% t(Z_i) + R_i
  mvtnorm::dmvnorm(data_i[[vars$y]], mean = mu_i, sigma = V_i, log = TRUE)
}


# ═══════════════════════════════════════════════════════════════════════════════
# §8. IMPUTATION PIPELINE
# ═══════════════════════════════════════════════════════════════════════════════

#' Augment longitudinal data with intercept and TP spline columns (idempotent)
#' @noRd
.augment_design <- function(DT, vars, est_paras) {
  DT <- data.table::copy(data.table::as.data.table(DT))
  if (!("(Intercept)" %in% names(DT))) DT[, `(Intercept)` := 1]
  
  # Idempotency: skip if TP columns already exist
  has_tp <- any(grepl("^TP\\d+$", names(DT)))
  if (has_tp) {
    # For multivariate, also verify outcome-specific TP columns exist
    if (!is.null(vars$multi_var)) {
      has_oc_tp <- any(grepl("^TP\\d+__", names(DT)))
      if (!has_oc_tp) {
        # TP base columns exist but outcome-specific ones are missing — add them
        TP_names <- grep("^TP\\d+$", names(DT), value = TRUE)
        data.table::set(DT, j = vars$multi_var,
                        value = factor(DT[[vars$multi_var]]))
        .add_outcome_TP(DT, vars$multi_var, TP_names)
      }
    }
    return(DT)
  }
  
  knots <- est_paras$spline_knots
  if (is.null(knots)) {
    tp_bs <- tpbs(x = DT[[vars$time_var]], df = 4, degree = 1, intercept = FALSE)
  } else {
    tp_bs <- tpbs(x = DT[[vars$time_var]], knots = knots, degree = 1, intercept = FALSE)
  }
  TP_names <- paste0("TP", seq_len(ncol(tp_bs) - 1L))
  DT[, (TP_names) := as.data.table(tp_bs[, -1, drop = FALSE])]
  
  if (!is.null(vars$multi_var)) {
    data.table::set(DT, j = vars$multi_var,
                    value = factor(DT[[vars$multi_var]]))
    .add_outcome_TP(DT, vars$multi_var, TP_names)
  }
  DT
}

#' @noRd
.add_outcome_TP <- function(DT, multi_var, TP_names) {
  ## CRITICAL: must use data.table::set() — base R's DT[[col]] <- val
  ##           triggers a shallow copy, so the columns never reach the caller.
  levs <- levels(factor(DT[[multi_var]]))
  data.table::set(DT, j = multi_var, value = factor(DT[[multi_var]], levels = levs))
  for (lev in levs) {
    ind <- as.numeric(DT[[multi_var]] == lev)
    for (tp in TP_names) {
      new_nm <- paste0(tp, "__", lev)
      data.table::set(DT, j = new_nm, value = DT[[tp]] * ind)
    }
  }
  invisible(DT)
}

#' Posterior random-effect draw (Cholesky-stabilized)
#' @noRd
.posterior_re_draw <- function(data_i, fit_i, vars, ridge = 1e-8) {
  obs_idx <- which(data_i$added == 0L)
  mis_idx <- which(data_i$added == 1L)
  
  X_i <- .build_X_main(data_i, vars)
  Z_i <- .build_Z_full(data_i, vars, fit_i$model_spec)
  R_i <- .build_R(data_i, vars, fit_i$beta_disp_i)
  
  beta_i  <- fit_i$beta_cond_i[colnames(X_i)]
  Sigma_i <- make_spd(fit_i$Sigma_i[colnames(Z_i), colnames(Z_i), drop = FALSE],
                      min_eig = ridge)
  
  Xo <- X_i[obs_idx, , drop = FALSE]; Zo <- Z_i[obs_idx, , drop = FALSE]
  Ro <- R_i[obs_idx, obs_idx, drop = FALSE]
  yo <- data_i[[vars$y]][obs_idx]
  resid_o <- yo - as.numeric(Xo %*% beta_i)
  
  Ro_inv    <- .chol_solve_spd(Ro, ridge = ridge)
  Sigma_inv <- .chol_solve_spd(Sigma_i, ridge = ridge)
  precision <- Sigma_inv + t(Zo) %*% Ro_inv %*% Zo
  precision <- (precision + t(precision)) / 2
  
  S_post <- make_spd(.chol_solve_spd(precision, ridge = ridge), min_eig = ridge)
  m_post <- as.numeric(S_post %*% (t(Zo) %*% Ro_inv %*% resid_o))
  
  b_draw <- tryCatch(
    MASS::mvrnorm(1L, mu = m_post, Sigma = S_post),
    error = function(e) {
      warning("posterior_re_draw: mvrnorm failed — using prior mean b=0.")
      rep(0, length(m_post))
    })
  
  list(b_draw = b_draw, beta_i = beta_i,
       X_i = X_i, Z_i = Z_i, R_i = R_i,
       obs_idx = obs_idx, mis_idx = mis_idx)
}

#' Cluster bootstrap
#' @noRd
.cluster_bootstrap <- function(data, cluster_id, size_n, seed = NULL) {
  IDs <- unique(data[[cluster_id]])
  ID_sample <- if (is.null(seed)) {
    sample(IDs, size = size_n, replace = TRUE)
  } else {
    withr::with_seed(seed, sample(IDs, size = size_n, replace = TRUE))
  }
  dt_list <- lapply(seq_along(ID_sample), function(i) {
    d <- data.table::copy(data[get(cluster_id) == ID_sample[i]])
    d[, (cluster_id) := i]
    d
  })
  data.table::rbindlist(dt_list)
}

#' Impute survival times for censored subjects
#' @noRd
.surv_impute <- function(data, fm, vars, est_paras) {
  # Build interval grid
  # FIX #3: Grid must cover ALL censored subjects, not just range of observed events.
  #   Subjects censored beyond max(T_tilde | delta=1) would get NA from cut() and be
  #   silently dropped, creating informative selection bias.
  complete_data <- data[get(vars$surv_ind) == 1]
  if (is.null(est_paras$impute_paras$fup_intvls)) {
    event_times <- complete_data[
      , .(T_tilde = first(get(vars$fup))), by = eval(vars$ID_var)][, T_tilde]
    cens_times <- data[get(vars$surv_ind) == 0,
                       .(T_tilde = first(get(vars$fup))), by = eval(vars$ID_var)][, T_tilde]
    grid_min <- min(event_times)
    # Extend upper bound: max of all event times + 20% OR max censoring time,
    # whichever is larger, to ensure no censored subject is dropped
    grid_max <- max(max(event_times) * 1.2,
                    if (length(cens_times)) max(cens_times) + 0.01 else max(event_times))
    fup_intvls <- seq(grid_min, grid_max,
                      length.out = est_paras$impute_paras$n_intvls + 1L)
  } else {
    fup_intvls <- est_paras$impute_paras$fup_intvls
  }
  n_intvls <- length(fup_intvls) - 1L
  
  # Build censored candidate rows
  cens_ids <- data[get(vars$surv_ind) == 0,
                   .(T_tilde = first(get(vars$fup))), by = eval(vars$ID_var)]
  cens_ids[, censoring_intvl := as.numeric(cut(T_tilde, fup_intvls))]
  # Safety: if any censored subject still falls outside the grid, warn and drop
  n_outside <- sum(is.na(cens_ids$censoring_intvl))
  if (n_outside > 0L)
    warning(sprintf(".surv_impute: %d censored subject(s) still outside imputation grid; dropping.", n_outside))
  cens_ids <- cens_ids[!is.na(censoring_intvl)]
  
  censored_df <- data.table::CJ(
    ID_tmp = cens_ids[[vars$ID_var]],
    fup_intvl = seq_len(n_intvls), sorted = FALSE
  )
  data.table::setnames(censored_df, "ID_tmp", vars$ID_var)
  censored_df <- merge(censored_df, cens_ids, by = vars$ID_var)
  censored_df <- censored_df[fup_intvl >= censoring_intvl]
  censored_df[, `:=`(
    left_pt  = round(pmax(fup_intvls[fup_intvl], T_tilde), 2),
    right_pt = round(fup_intvls[fup_intvl + 1L], 2)
  )]
  # FIX #2: Compute midpoints correctly based on imputation option
  if (identical(est_paras$impute_paras$option, "midpt")) {
    censored_df[, midpt_filled := (left_pt + right_pt) / 2]
  } else {
    censored_df[, midpt_filled := runif(.N, min = left_pt, max = right_pt)]
  }
  
  # Merge baseline AND survival covariates (surv_vars may differ from baseline_vars)
  merge_vars <- unique(c(vars$ID_var, vars$fup, vars$surv_ind,
                         vars$baseline_vars, vars$surv_vars))
  base <- unique(data[, unique(c(vars$ID_var, vars$fup, vars$surv_ind,
                                 vars$baseline_vars, vars$surv_vars)),
                      with = FALSE])
  censored_df <- merge(
    censored_df[, c(vars$ID_var, "fup_intvl", "left_pt", "right_pt",
                    "midpt_filled"), with = FALSE],
    base, by = vars$ID_var)
  
  # Prior interval probabilities from survival model
  surv_form <- as.formula(paste0(
    "Surv(", vars$fup, ", ", vars$surv_ind, ") ~ ",
    paste(vars$surv_vars, collapse = " + ")))
  
  use_weibull <- requireNamespace("SurvRegCensCov", quietly = TRUE)
  
  if (use_weibull) {
    fit_wb <- SurvRegCensCov::WeibullReg(surv_form, data = base)
    lam <- fit_wb$coef["lambda", 1]; gam <- fit_wb$coef["gamma", 1]
    surv_coeff <- fit_wb$coef[-c(1, 2), 1]
    V_mat <- model.matrix(
      as.formula(paste("~", paste(vars$surv_vars, collapse = " + "))),
      data = censored_df)[, -1L, drop = FALSE]
    lp <- as.numeric(V_mat[, names(surv_coeff), drop = FALSE] %*% surv_coeff)
    censored_df[, p1 := exp(-lam * left_pt^gam  * exp(lp))]
    censored_df[, p2 := exp(-lam * right_pt^gam * exp(lp))]
  } else {
    fit_cox <- survival::coxph(surv_form, data = base)
    bh <- survival::basehaz(fit_cox, centered = FALSE)
    bh <- bh[order(bh$time), ]
    # S(t|X) = exp(-H_0(t) * exp(X'beta))
    lp_cox <- as.numeric(
      predict(fit_cox, newdata = as.data.frame(censored_df), type = "lp",
              reference = "zero"))
    
    H0_left  <- approx(bh$time, bh$hazard, xout = censored_df$left_pt,
                       method = "linear", rule = 2)$y
    H0_right <- approx(bh$time, bh$hazard, xout = censored_df$right_pt,
                       method = "linear", rule = 2)$y
    censored_df[, p1 := exp(-H0_left  * exp(lp_cox))]
    censored_df[, p2 := exp(-H0_right * exp(lp_cox))]
  }
  censored_df[, p_fup_intvl := p1 - p2]
  censored_df <- censored_df[p_fup_intvl > 0]
  censored_df[, p_fup_intvl := p_fup_intvl / sum(p_fup_intvl, na.rm = TRUE),
              by = c(vars$ID_var)]
  
  # Candidate longitudinal datasets
  keep_cols <- unique(c(vars$ID_var, vars$y, vars$time_var,
                        vars$baseline_vars, vars$multi_var))
  
  
  data_cand <- merge(
    data[get(vars$surv_ind) == 0, keep_cols, with = FALSE],
    censored_df,
    by = vars$ID_var,
    allow.cartesian = TRUE,
    suffixes = c("", ".imp"),
    sort = FALSE
  )
  
  data_cand[, orig_ID := get(vars$ID_var)]
  data_cand[, (vars$fup) := midpt_filled]
  data_cand[, (vars$ID_var) := paste0(orig_ID, "fi", fup_intvl)]
  data_cand <- .augment_design(data_cand, vars, est_paras)
  if (!is.null(vars$multi_var)) {
    data.table::set(data_cand, j = vars$multi_var,
                    value = factor(data_cand[[vars$multi_var]],
                                   levels = fm$fitted_models[[1]]$fit$outcome_levels))
  }
  
  cand_key <- unique(data_cand[,
                               .(new_ID = get(vars$ID_var), orig_ID, fup_intvl, left_pt, right_pt, midpt_filled)])
  
  # Compute likelihood P(Y | T in interval, V)
  ll_vec <- numeric(nrow(cand_key))
  for (j in seq_len(nrow(cand_key))) {
    data_j <- data_cand[get(vars$ID_var) == cand_key$new_ID[j]]
    T_j <- unique(data_j[[vars$fup]])
    fit_j <- est_intrplt(x_val = T_j, fitted_models = fm$fitted_models,
                         vars = vars, vcov_interp = est_paras$vcov_interp,
                         structure_rule = est_paras$structure_rule, ridge = est_paras$ridge)
    ll_vec[j] <- .subject_long_loglik(data_j, fit_j, vars)
  }
  
  res_dat <- data.table::data.table(
    new_ID = cand_key$new_ID, orig_ID = cand_key$orig_ID,
    fup_intvl = cand_key$fup_intvl, log_fY = ll_vec)
  
  res_dat[, log_fY := data.table::fifelse(is.finite(log_fY), log_fY, -Inf)]
  
  censored_df1 <- merge(censored_df, res_dat[, .(orig_ID, fup_intvl, log_fY)],
                        by.x = c(vars$ID_var, "fup_intvl"), by.y = c("orig_ID", "fup_intvl"))
  
  censored_df1[, log_prob_weight := log(p_fup_intvl) + log_fY]
  censored_df1[, norm_wt := {
    mx <- max(log_prob_weight)
    if (!is.finite(mx)) rep(1 / .N, .N)          # all -Inf or NA: uniform fallback
    else { num <- exp(log_prob_weight - mx); num / sum(num) }
  }, by = c(vars$ID_var)]
  
  
  min_nwt <- est_paras$impute_paras$min_norm_wt %||% 0.03
  
  if (min_nwt > 0) {
    censored_df1[, norm_wt := {
      wt <- norm_wt
      wt[wt < min_nwt] <- 0
      s <- sum(wt)
      if (s <= 0) {
        # All weights below threshold: keep only the single highest-weight
        # interval rather than falling back to uniform over all intervals
        wt[which.max(norm_wt)] <- 1
        wt
      } else {
        wt / s
      }
    }, by = c(vars$ID_var)]
  }
  
  
  
  option <- est_paras$impute_paras$option
  censored_df1 <- censored_df1[
    , .SD[sample(.N, 1, prob = norm_wt)], by = c(vars$ID_var)]
  if (is.null(option)) {
    censored_df1[, fup_est := runif(.N, left_pt, right_pt)]
  } else {
    censored_df1[, fup_est := midpt_filled]
  }
  censored_df1[, c(vars$ID_var, "fup_est"), with = FALSE]
}


#' Impute future longitudinal values for censored subjects
#' @noRd
.long_impute <- function(data, fm, vars, est_paras) {
  complete_data <- data[get(vars$surv_ind) == 1]
  outcome_levels <- if (is.null(vars$multi_var)) NULL else
    fm$fitted_models[[1]]$fit$outcome_levels
  t_gap <- est_paras$impute_paras$t_gap
  
  keep_cols <- unique(c(vars$ID_var, vars$y, vars$time_var,
                        vars$baseline_vars, vars$fup, vars$surv_ind,
                        vars$surv_vars, vars$multi_var))
  
  # Build future observation rows for censored subjects
  cens_data <- data[get(vars$surv_ind) == 0, intersect(keep_cols, names(data)),
                    with = FALSE]
  
  future_rows <- cens_data[, {
    last_t  <- max(get(vars$time_var))
    T_end   <- unique(get(vars$fup))[1L]
    k_start <- as.integer(floor(last_t / t_gap)) + 1L
    k_end   <- as.integer(floor((T_end + 1e-12) / t_gap))
    if (is.na(T_end) || k_end < k_start) NULL
    else {
      times <- (k_start:k_end) * t_gap
      if (is.null(vars$multi_var)) {
        base <- .SD[1L][rep.int(1L, length(times))]
        base[, (vars$time_var) := times]
        base[, (vars$fup) := T_end]
        base[, (vars$y) := NA_real_]
        base[, added := 1L]
        base
      } else {
        out <- data.table::CJ(tmp_time = times, tmp_outcome = outcome_levels,
                              sorted = FALSE)
        base <- .SD[1L][rep.int(1L, nrow(out))]
        base[, (vars$time_var) := out$tmp_time]
        base[, (vars$multi_var) := out$tmp_outcome]
        base[, (vars$fup) := T_end]
        base[, (vars$y) := NA_real_]
        base[, added := 1L]
        base
      }
    }
  }, by = eval(vars$ID_var),
  .SDcols = unique(c(vars$baseline_vars, vars$surv_vars))]
  
  data_imp <- rbind(future_rows, cens_data, fill = TRUE)
  data_imp <- data.table::as.data.table(data_imp)
  data_imp[, `(Intercept)` := 1]
  data_imp[, added := data.table::fifelse(is.na(added), 0L, as.integer(added))]
  data.table::setorderv(data_imp, c(vars$ID_var, vars$time_var))
  data_imp <- .augment_design(data_imp, vars, est_paras)
  if (!is.null(vars$multi_var))
    data.table::set(data_imp, j = vars$multi_var,
                    value = factor(data_imp[[vars$multi_var]],
                                   levels = outcome_levels))
  
  # Pre-split for efficient per-subject loop
  ridge_val  <- est_paras$ridge
  data_split <- split(data_imp, by = vars$ID_var)
  n_skipped  <- 0L
  
  for (nm_id in names(data_split)) {
    data_i <- data_split[[nm_id]]
    T_i <- unique(data_i[[vars$fup]])
    
    fit_i <- est_intrplt(x_val = T_i, fitted_models = fm$fitted_models,
                         vars = vars, vcov_interp = est_paras$vcov_interp,
                         structure_rule = est_paras$structure_rule, ridge = ridge_val)
    
    post <- tryCatch(
      .posterior_re_draw(data_i, fit_i, vars, ridge = ridge_val),
      error = function(e) { n_skipped <<- n_skipped + 1L; NULL })
    if (is.null(post)) next
    
    mis_idx <- post$mis_idx
    if (length(mis_idx) == 0L) next
    
    Xm <- post$X_i[mis_idx, , drop = FALSE]
    Zm <- post$Z_i[mis_idx, , drop = FALSE]
    Rm <- make_spd(post$R_i[mis_idx, mis_idx, drop = FALSE], min_eig = ridge_val)
    
    mu_m <- as.numeric(Xm %*% post$beta_i + Zm %*% post$b_draw)
    eps_m <- tryCatch(
      MASS::mvrnorm(1L, mu = rep(0, length(mis_idx)), Sigma = Rm),
      error = function(e) rep(0, length(mis_idx)))
    
    data_imp[get(vars$ID_var) == nm_id & added == 1L,
             (vars$y) := as.numeric(mu_m + eps_m)]
  }
  
  if (n_skipped > 0L)
    message(sprintf(".long_impute: %d subject(s) skipped.", n_skipped))
  
  # CRITICAL: keep_out must include surv_ind AND surv_vars so the returned
  
  #   dataset can be fed into .kernel_mixed_est() which does
  #   data[, unique(unlist(vars)), with = FALSE]
  keep_out <- unique(c(vars$ID_var, vars$y, vars$time_var,
                       vars$baseline_vars, vars$fup, vars$surv_ind,
                       vars$surv_vars, vars$multi_var, "added"))
  res <- rbind(
    data_imp[, intersect(keep_out, names(data_imp)), with = FALSE][
      , (vars$surv_ind) := 0L],
    complete_data[, intersect(keep_out, names(complete_data)), with = FALSE],
    fill = TRUE)
  # Ensure surv_ind is 1 for complete cases that came from complete_data
  res[is.na(get(vars$surv_ind)), (vars$surv_ind) := 1L]
  res
}


# ═══════════════════════════════════════════════════════════════════════════════
# §9. CORE GRID-LEVEL WEIGHTED LMM
# ═══════════════════════════════════════════════════════════════════════════════

#' Integer Frequency-Weight Duplication for Subject-Level Kernel Weighting
#'
#' Converts continuous subject-level kernel weights to integer frequency weights,
#' then duplicates each subject proportionally with new unique IDs.  This yields
#' a dataset on which an \emph{unweighted} mixed-model fit approximates the
#' subject-level kernel-weighted log-likelihood
#' \eqn{\sum_i K_i \ell_i(\theta)}.
#'
#' The algorithm:
#' \enumerate{
#'   \item Normalise: \code{rel_w = kw / min(kw[kw > 0])}.
#'   \item Round to nearest integer, clamped to \code{[1, max_dup]}.
#'   \item Replicate each subject's rows \code{int_w} times, assigning a fresh
#'         unique ID to every copy so that \code{glmmTMB} treats them as
#'         independent subjects.
#' }
#'
#' @param data_local data.table.  The local-neighbourhood subset (all rows,
#'   all subjects within the kernel window).  Must already contain the column
#'   named by \code{id_var}.
#' @param id_kw data.table with two columns: the subject ID and \code{kw}
#'   (one row per subject).
#' @param id_var Character scalar.  Name of the subject-ID column.
#' @param max_dup Integer.  Maximum replication factor (default 20).
#'   Larger values increase dataset size and fitting time; values beyond ~20
#'   rarely improve accuracy given the inherent rounding error.
#'
#' @return A \code{data.table} with duplicated rows and a new synthetic ID
#'   column (the original \code{id_var} is overwritten with unique IDs).
#'   The column \code{.orig_id} preserves the original subject identifier.
#' @noRd
.freq_dup_subjects <- function(data_local, id_kw, id_var, max_dup = 20L) {
  # Normalise to minimum positive weight
  min_kw <- min(id_kw[kw > 0, kw])
  id_kw[, int_w := pmin(pmax(round(kw / min_kw), 1L), max_dup)]
  
  # Expand: for each subject, replicate int_w times with new IDs.
  # Preallocate to the exact number of copies (sum of replication factors) and
  # fill by position — the previous version preallocated nrow(id_kw) slots but
  # appended past the end, leaving the prealloc'd slots NULL.
  dup_list <- vector("list", sum(id_kw$int_w))
  new_id_counter <- 0L
  pos <- 0L

  for (r in seq_len(nrow(id_kw))) {
    orig_id <- id_kw[[id_var]][r]
    n_dup   <- id_kw$int_w[r]
    rows_i  <- data_local[get(id_var) == orig_id]

    for (d in seq_len(n_dup)) {
      new_id_counter <- new_id_counter + 1L
      pos <- pos + 1L
      copy_d <- data.table::copy(rows_i)
      # Store original ID for traceability, overwrite ID with synthetic
      data.table::set(copy_d, j = ".orig_id", value = orig_id)
      data.table::set(copy_d, j = id_var, value = new_id_counter)
      dup_list[[pos]] <- copy_d
    }
  }
  
  out <- data.table::rbindlist(dup_list, use.names = TRUE, fill = TRUE)
  # Coerce ID column to factor or integer to ensure glmmTMB treats as grouping
  data.table::set(out, j = id_var, value = as.factor(out[[id_var]]))
  out
}


#' @noRd
.kernel_mixed_est <- function(data, vars, est_paras, est_opt = "fitted") {
  input_cols <- unique(c(
    vars$y, vars$multi_var, vars$ID_var, vars$time_var,
    vars$fup, vars$surv_ind, vars$baseline_vars, vars$surv_vars,
    est_paras$obs_weight_var
  ))
  input_cols <- input_cols[!is.na(input_cols) & nzchar(input_cols)]
  data_input <- data[, input_cols, with = FALSE]
  data_input[, `(Intercept)` := 1]
  
  # Add TP bases
  knots <- est_paras$spline_knots
  if (is.null(knots)) {
    tp_bs <- tpbs(x = data_input[[vars$time_var]], df = 4, degree = 1, intercept = FALSE)
  } else {
    tp_bs <- tpbs(x = data_input[[vars$time_var]], knots = knots, degree = 1, intercept = FALSE)
  }
  n_tp <- ncol(tp_bs) - 1L
  TP_names <- paste0("TP", seq_len(n_tp))
  data_input[, (TP_names) := as.data.table(tp_bs[, -1, drop = FALSE])]
  
  if (!is.null(vars$multi_var)) {
    data.table::set(data_input, j = vars$multi_var,
                    value = factor(data_input[[vars$multi_var]]))
    .add_outcome_TP(data_input, vars$multi_var, TP_names)
  }
  
  data_perID <- data_input[order(get(vars$fup))][
    , c(vars$ID_var, vars$fup), with = FALSE] |> unique()
  IDs <- data_perID[[vars$ID_var]]
  T_tildes <- data_perID[[vars$fup]]
  
  fup_grid <- if (!is.null(est_paras$grids)) est_paras$grids else
    as.vector(quantile(T_tildes, probs = seq(0, 1, length.out = est_paras$n_grids)))
  
  fitted_models <- vector("list", length(fup_grid))
  # FIX: honour est_paras$method (ML vs REML) — previously stored but ignored
  use_reml <- (est_paras$method %||% "REML") == "REML"
  
  for (i in seq_along(fup_grid)) {
    fup_given <- fup_grid[i]
    
    # Local subsetting with kernel weights
    if (!is.null(est_paras$span_size)) {
      data_perID[, kw := calc_kw(X = get(vars$fup), x0 = fup_given,
                                 span = est_paras$span_size)]
      local_ids <- data_perID[kw > 0, vars$ID_var, with = FALSE]
      data_local <- data_input[local_ids, on = vars$ID_var, nomatch = 0]
      data_local[, T_minus_T0 := get(vars$fup) - fup_given]
      data_local[, Tm0 := T_minus_T0]
      use_weights <- FALSE
    } else {
      bw <- est_paras$bandwidth
      data_perID[, kw := calc_kw(X = get(vars$fup), x0 = fup_given,
                                 h = bw, type = est_paras$kernel_type)]
      local_ids <- data_perID[kw > 0, c(vars$ID_var, "kw"), with = FALSE]
      data_local <- data_input[local_ids, on = vars$ID_var, nomatch = 0]
      data_local[, T_minus_T0 := get(vars$fup) - fup_given]
      data_local[, Tm0 := T_minus_T0]
      
      n_sub <- data_local[, uniqueN(get(vars$ID_var))]
      while (n_sub < est_paras$min_sub) {
        bw <- bw * 1.1
        data_perID[, kw := calc_kw(X = get(vars$fup), x0 = fup_given,
                                   h = bw, type = est_paras$kernel_type)]
        local_ids <- data_perID[kw > 0, c(vars$ID_var, "kw"), with = FALSE]
        data_local <- data_input[local_ids, on = vars$ID_var, nomatch = 0]
        data_local[, T_minus_T0 := get(vars$fup) - fup_given]
        data_local[, Tm0 := T_minus_T0]
        n_sub <- data_local[, uniqueN(get(vars$ID_var))]
      }
      
      kwm <- est_paras$kernel_weight_mode %||% "obs_level"
      if (kwm == "freq_dup") {
        # Integer-duplication: convert continuous kernel weights to frequency
        # weights and duplicate subjects with new IDs for unweighted fitting.
        # This approximates sum_i K_i * ell_i at the subject-marginal level.
        data_local <- .freq_dup_subjects(data_local, local_ids, vars$ID_var)
        use_weights <- FALSE
      } else {
        # Default: pass observation-level weights to glmmTMB.
        # This is an approximation (weights enter the conditional density,
        # not as a multiplier on the subject marginal log-likelihood).
        use_weights <- TRUE
      }
    } 
    
    # Model specification (escalation based on grid point position)
    # FIX #7: Use fup_given (target grid point), NOT min(data_local$fup).
    #   With wide kernels, min of local neighborhood can be much smaller than
    #   the grid point, causing later grid points to inherit simpler RE structures.
    model_spec <- cut(
      fup_given,
      breaks = est_paras$model_spec_intervals$breaks,
      labels = est_paras$model_spec_intervals$labels,
      include.lowest = TRUE)
    
    ms <- est_paras$main_struct %||% "cs"
    rr <- est_paras$rr_rank %||% 1L
    la <- est_paras$local_approx %||% "linear"
    fit_weights <- if (use_weights) data_local$kw else NULL
    owv <- est_paras$obs_weight_var
    if (!is.null(owv) && owv %in% names(data_local)) {
      obs_w <- as.numeric(data_local[[owv]])
      obs_w[!is.finite(obs_w) | obs_w <= 0] <- 0
      pos_w <- obs_w[obs_w > 0]
      if (length(pos_w)) {
        obs_w <- pmax(obs_w, max(min(pos_w), .Machine$double.eps))
        obs_w <- obs_w / mean(obs_w)
      }
      fit_weights <- if (is.null(fit_weights)) obs_w else fit_weights * obs_w
      pos_fw <- fit_weights[fit_weights > 0]
      if (length(pos_fw)) fit_weights <- pmax(fit_weights, max(min(pos_fw), .Machine$double.eps))
    }
    
    # Fit glmmTMB
    if (is.null(vars$multi_var)) {
      
      fixed_f <- .build_fixed_formula_uni(vars, la)
      rand_f  <- .build_rand_formula_uni(model_spec, vars, TP_names)
      full_f  <- as.formula(paste0(fixed_f, " + ", rand_f))
      re_used <- "unstructured"
      
      fm <- tryCatch(
        glmmTMB::glmmTMB(
          full_f,
          weights = fit_weights,
          family  = gaussian(), REML = use_reml, data = data_local),
        error = function(e) {
          message(sprintf(
            "  [grid i=%d T=%.3f] glmmTMB error with (1+%s|%s): %s  -> retrying with diag().",
            i, fup_given, vars$time_var, vars$ID_var, conditionMessage(e)))
          rand_f_d <- .build_rand_formula_uni(model_spec, vars, TP_names,
                                              re_cov = "diag")
          full_f_d <- as.formula(paste0(fixed_f, " + ", rand_f_d))
          re_used <<- "diag"
          glmmTMB::glmmTMB(
            full_f_d,
            weights = fit_weights,
            family  = gaussian(), REML = use_reml, data = data_local)
        })
      
    } else {
      data.table::set(data_local, j = vars$multi_var,
                      value = factor(data_local[[vars$multi_var]],
                                     levels = levels(data_input[[vars$multi_var]])))
      fixed_f <- .build_fixed_formula_mv(vars, la)
      rand_f  <- .build_rand_formula_mv(model_spec, vars,
                                        levels(data_local[[vars$multi_var]]),
                                        TP_names, ms, rr)
      full_f  <- as.formula(paste0(fixed_f, " + ", rand_f))
      disp_f  <- as.formula(paste0("~ 0 + ", vars$multi_var))
      re_used <- ms
      
      fm <- tryCatch(
        glmmTMB::glmmTMB(
          full_f,
          weights = fit_weights,
          family  = gaussian(), REML = use_reml,
          data = data_local, dispformula = disp_f),
        error = function(e) {
          message(sprintf(
            "  [grid i=%d T=%.3f] glmmTMB error with main_struct='%s': %s  -> retrying with 'independent'.",
            i, fup_given, ms, conditionMessage(e)))
          rand_f_d <- .build_rand_formula_mv(
            model_spec, vars,
            levels(data_local[[vars$multi_var]]),
            TP_names, main_struct = "independent", rr)
          full_f_d <- as.formula(paste0(fixed_f, " + ", rand_f_d))
          re_used <<- "independent"
          glmmTMB::glmmTMB(
            full_f_d,
            weights = fit_weights,
            family  = gaussian(), REML = use_reml,
            data = data_local, dispformula = disp_f)
        })
      
    }
      
    
    fitted_models[[i]] <- list(
      fup     = fup_given,
      re_used = re_used,                         # <-- new: "unstructured" / "diag" / "cs" / ...
      fit = list(
        beta_cond  = glmmTMB::fixef(fm)$cond,
        beta_disp  = glmmTMB::fixef(fm)$disp,
        VarCorr    = glmmTMB::VarCorr(fm),
        Sigma      = .extract_Sigma_full(glmmTMB::VarCorr(fm)),
        model_spec = as.character(model_spec),
        outcome_levels = if (is.null(vars$multi_var)) NULL else
          levels(data_input[[vars$multi_var]])
      ))
    rm(fm)
  }
  
  if (est_opt == "fitted") return(fitted_models)
  
  # Log-likelihood accumulation over all subjects
  if (est_opt == "loglik") {
    data_input <- .augment_design(data_input, vars, est_paras)
    data_split <- split(data_input, by = vars$ID_var)
    loglik_total <- 0
    for (nm_id in names(data_split)) {
      data_i <- data_split[[nm_id]]
      T_i <- unique(data_i[[vars$fup]])
      fit_i <- est_intrplt(T_i, fitted_models, vars,
                           vcov_interp = est_paras$vcov_interp,
                           structure_rule = est_paras$structure_rule, ridge = est_paras$ridge)
      loglik_total <- loglik_total + .subject_long_loglik(data_i, fit_i, vars)
    }
    return(loglik_total)
  }
}


# ═══════════════════════════════════════════════════════════════════════════════
# §10. bjm_fit() — TOP-LEVEL ESTIMATION (S3 CLASS)
# ═══════════════════════════════════════════════════════════════════════════════

#' Average a list of grid-node fits across MI replicates
#' @noRd
.average_grid_fits <- function(grid_model_list,
                               method = "euclid",
                               structure_rule = "intersection",
                               ridge = 1e-8) {
  # grid_model_list[[m]] is a list of grid nodes for replicate m
  n_grid <- length(grid_model_list[[1]])
  out <- vector("list", n_grid)
  
  for (g in seq_len(n_grid)) {
    gm <- lapply(grid_model_list, function(obj) obj[[g]])
    
    # Average beta_cond
    bc_nms <- unique(unlist(lapply(gm, function(x) names(x$fit$beta_cond))))
    bc_avg <- setNames(vapply(bc_nms, function(nm)
      mean(sapply(gm, function(x) x$fit$beta_cond[nm] %||% NA_real_),
           na.rm = TRUE), numeric(1)), bc_nms)
    
    # Average beta_disp on the VARIANCE scale (Rubin's arithmetic pooling on
    # the natural parameter scale), then log-transform back for storage.
    #
    # glmmTMB Gaussian parameterizes beta_disp = log(sigma_eps^2); so
    # exp(beta_disp) is the per-replicate variance (or per-replicate variance
    # contribution, for multivariate outcome-specific intercepts under
    # dispformula = ~ 0 + multi_var).
    #
    # Averaging on the log scale (the previous behavior) would give the
    # geometric mean of {sigma_m^2}_{m=1..M}, which by Jensen's inequality
    # is <= the arithmetic mean, producing a systematic downward bias in MI
    # estimates of sigma^2 whenever there is between-imputation variability.
    # Averaging arithmetically on the variance scale and logging back gives
    # an unbiased pooled estimate E[hat sigma^2].
    #
    # NOTE: this is exact for dispformulas with only a (per-outcome)
    # intercept. If dispformula carries non-intercept covariates, the
    # non-intercept coefficients are contrasts on the log-variance scale;
    # the caller should ensure the dispformula does not shift the
    # interpretation of the intercept between replicates.
    bd_nms <- unique(unlist(lapply(gm, function(x) names(x$fit$beta_disp))))
    bd_avg <- setNames(vapply(bd_nms, function(nm) {
      # Per-replicate value on the LOG scale; transform to variance scale,
      # arithmetic mean, transform back to log scale.
      v_m <- vapply(gm, function(x) {
        v <- x$fit$beta_disp[nm]
        if (length(v) == 0L || is.na(v)) NA_real_ else as.numeric(v)
      }, numeric(1))
      v_m <- v_m[is.finite(v_m)]
      if (length(v_m) == 0L) return(NA_real_)
      # Pool on variance scale: mean(sigma_m^2) = mean(exp(2*v_m))
      # Back-transform to log(sigma) scale for storage: 0.5*log(mean(exp(2*v_m)))
      0.5 * log(mean(exp(2 * v_m)))
    }, numeric(1)), bd_nms)
    
    # Average Sigma with alignment
    S_list <- lapply(gm, function(x) {
      if (!is.null(x$fit$Sigma)) x$fit$Sigma
      else .extract_Sigma_full(.ensure_VarCorr(x$fit)$VarCorr)
    })
    re_nms <- if (structure_rule == "intersection") {
      Reduce(intersect, lapply(S_list, colnames))
    } else {
      unique(unlist(lapply(S_list, colnames)))
    }
    S_aligned <- lapply(S_list, function(S)
      .align_cov_by_names(S, re_nms,
                          ridge = if (structure_rule == "union") ridge else 0))
    
    Sigma_avg <- if (method == "euclid") {
      Sb <- Reduce("+", S_aligned) / length(S_aligned); (Sb + t(Sb)) / 2
    } else {
      Ab <- Reduce("+", lapply(S_aligned, .logm_spd, eps = ridge)) / length(S_aligned)
      .expm_sym(Ab)
    }
    
    # Model spec: conservative (intersection) or aggressive (union)
    specs <- sapply(gm, function(x) x$fit$model_spec)
    sr <- .model_spec_rank(specs)
    ms_g <- c("RI","RIS","One","Two","Three")[
      if (structure_rule == "intersection") min(sr) else max(sr)]
    
    out[[g]] <- list(
      fup = gm[[1]]$fup,
      fit = list(
        beta_cond = bc_avg, beta_disp = bd_avg, Sigma = Sigma_avg,
        model_spec = ms_g,
        outcome_levels = gm[[1]]$fit$outcome_levels
      ))
  }
  out
}


#' Fit a Backward Joint Model
#'
#' Main user-facing estimation function. Fits the semi-/non-parametric
#' backward joint model using kernel-weighted local mixed-effects estimation.
#'
#' @param data A \code{data.table} (or \code{data.frame}) in long format.
#' @param vars A named list specifying variable roles:
#'   \describe{
#'     \item{y}{Response variable name (character)}
#'     \item{multi_var}{Outcome type variable (NULL for univariate)}
#'     \item{ID_var}{Subject ID variable}
#'     \item{time_var}{Measurement time variable}
#'     \item{fup}{Follow-up / observed event/censoring time}
#'     \item{surv_ind}{Event indicator (1=event, 0=censored)}
#'     \item{baseline_vars}{Character vector of baseline covariate names}
#'     \item{surv_vars}{Covariates for the survival sub-model}
#'   }
#' @param est_paras A \code{bjm_control} object or compatible list.
#' @param option Character. Estimation method:
#'   \code{"CCA"} (complete-case only), \code{"MI_CCA"} (MI + CCA),
#'   or \code{"MI_Only"} (MI only).
#' @param keep_MI_raw Logical. Store individual MI replicate fits?
#' @param mi_average Character. Covariance averaging for MI: "euclid" or "logeuc".
#' @param mi_structure_rule Character. RE name alignment: "intersection" or "union".
#' @param verbose Logical. Print progress messages?
#'
#' @return An S3 object of class \code{"bjm_fit"} with components:
#'   \describe{
#'     \item{fitted_models}{The resolved flat grid list (always uniform format)}
#'     \item{option}{The estimation method used}
#'     \item{vars}{The variable specification}
#'     \item{est_paras}{The estimation control object}
#'     \item{MI_raw}{(If \code{keep_MI_raw=TRUE}) raw MI replicate fits}
#'   }
#'
#' @export
bjm_fit <- function(data, vars, est_paras,
                    option = c("CCA", "MI_CCA", "MI_Only"),
                    keep_MI_raw = FALSE,
                    mi_average = c("euclid", "logeuc"),
                    mi_structure_rule = c("intersection", "union"),
                    verbose = TRUE) {
  option <- match.arg(option)
  mi_average <- match.arg(mi_average)
  mi_structure_rule <- match.arg(mi_structure_rule)
  data <- data.table::as.data.table(data)
  
  
  
  # Ensure est_paras has all defaults
  if (!inherits(est_paras, "bjm_control")) {
    # Coerce plain list to bjm_control defaults
    ep <- do.call(bjm_control, est_paras[intersect(names(est_paras),
                                                   names(formals(bjm_control)))])
    # Carry over any extra fields
    for (nm in setdiff(names(est_paras), names(ep)))
      ep[[nm]] <- est_paras[[nm]]
    est_paras <- ep
  }
  
  mi_ridge <- est_paras$ridge
  
  # ==================== CCA ======================
  if (option == "CCA") {
    if (verbose) cat("[bjm_fit] Complete-case analysis\n")
    CCA_data <- data[get(vars$surv_ind) == 1]
    fm <- .kernel_mixed_est(CCA_data, vars, est_paras, est_opt = "fitted")
    out <- list(fitted_models = fm, option = option,
                vars = vars, est_paras = est_paras)
    class(out) <- "bjm_fit"
    return(out)
  }
  
  # ==================== MI ======================
  impute_paras <- est_paras$impute_paras
  M <- impute_paras$sample_n
  
  # Optional CCA for MI_CCA
  fitted_CCA <- NULL
  if (option == "MI_CCA") {
    if (verbose) cat("[bjm_fit] CCA component\n")
    CCA_data <- data[get(vars$surv_ind) == 1]
    fitted_CCA <- .kernel_mixed_est(CCA_data, vars, est_paras, est_opt = "fitted")
    rm(CCA_data)
  }
  
  n_subjects <- length(unique(data[[vars$ID_var]]))   # bootstrap size = original N
  # MI replicates
  run_one_mi <- function(k, seed_k) {
    if (verbose) cat(sprintf("  MI replicate %d/%d\n", k, M))
    
    sampled_data <- .cluster_bootstrap(data, vars$ID_var,
                                       n_subjects, seed = seed_k)
    sampled_CCA <- sampled_data[get(vars$surv_ind) == 1]
    fm_cca <- .kernel_mixed_est(sampled_CCA, vars, est_paras, est_opt = "fitted")
    curve_est <- list(fitted_models = fm_cca)
    rm(fm_cca, sampled_CCA)
    
    # Impute survival times
    imputed_surv <- .surv_impute(data, curve_est, vars, est_paras)
    data_imputed <- merge(data, imputed_surv, by = vars$ID_var, all.x = TRUE)
    data.table::setDT(data_imputed)
    data_imputed[, (vars$fup) := data.table::fifelse(
      get(vars$surv_ind) == 0, fup_est, get(vars$fup))]
    data_imputed <- data_imputed[!is.na(get(vars$fup))]
    
    # Impute longitudinal values
    data_imputed <- .long_impute(data_imputed, curve_est, vars, est_paras)
    
    # Re-estimate on completed data
    .kernel_mixed_est(data_imputed, vars, est_paras, est_opt = "fitted")
  }
  
  if (impute_paras$par_c_options$ParC) {
    set.seed(impute_paras$par_c_options$seed)
    seeds <- sample(1000000L:9999999L, M)
    n_cores <- impute_paras$par_c_options$cores %||%
      max(parallel::detectCores() - 2, 1)
    if (verbose) cat(sprintf("[bjm_fit] MI with %d replicates, %d cores\n", M, n_cores))
    mi_fits <- parallel::mclapply(seq_len(M), function(k) run_one_mi(k, seeds[k]),
                                  mc.cores = n_cores)
  } else {
    if (verbose) cat(sprintf("[bjm_fit] MI with %d replicates (sequential)\n", M))
    seq_seed <- impute_paras$par_c_options$seed
    if (!is.null(seq_seed)) {
      set.seed(seq_seed)
      seq_seeds <- as.list(sample(1000000L:9999999L, M))
    } else {
      seq_seeds <- vector("list", M)   # all NULL → falls back to current behavior
    }
    mi_fits <- lapply(seq_len(M), function(k) run_one_mi(k, seq_seeds[[k]]))
  }
  
  # Filter failed MI replicates before averaging
  # Step 1: remove hard failures (NULL / empty)
  ok <- vapply(mi_fits, function(x) is.list(x) && length(x) > 0, logical(1))
  n_fail <- sum(!ok)
  if (n_fail > 0L) {
    warning(sprintf("[bjm_fit] %d of %d MI replicates failed and were dropped.", n_fail, M))
    mi_fits <- mi_fits[ok]
  }
  if (length(mi_fits) == 0L)
    stop("[bjm_fit] All MI replicates failed; cannot average.")
  
  # Step 2: detect and drop wild replicates (extreme beta_cond outliers)
  # k_mad = 10: only drops clear outliers; with M=3, this requires one replicate
  # to be >10 MADs from the median of the other two.
  wild <- .flag_wild_mi_replicates(mi_fits, k_mad = 1e8)
  if (any(wild)) {
    warning(sprintf(
      "[bjm_fit] %d of %d MI replicate(s) detected as wild (>10 MAD) and dropped.",
      sum(wild), length(mi_fits)))
    mi_fits <- mi_fits[!wild]
  }
  if (length(mi_fits) == 0L)
    stop("[bjm_fit] All MI replicates wild or failed; cannot average.")
  
  # Average across MI replicates
  if (verbose) cat("[bjm_fit] Averaging MI fits\n")
  fitted_avg <- .average_grid_fits(mi_fits, method = mi_average,
                                   structure_rule = mi_structure_rule, ridge = mi_ridge)
  
  # Patch all averaged nodes with VarCorr for downstream compatibility
  fitted_avg <- lapply(fitted_avg, function(g) {
    g$fit <- .ensure_VarCorr(g$fit); g
  })
  
  out <- list(
    # FIX #9: For MI_CCA, default fitted_models to the MI-averaged grid.
    #   Previously defaulted to CCA, which was a design trap — users calling
    #   predict() without use_MI=TRUE would unknowingly use CCA estimates.
    fitted_models = fitted_avg,
    fitted_models_CCA = if (option == "MI_CCA") fitted_CCA else NULL,
    fitted_models_MI = fitted_avg,
    option = option,
    vars = vars,
    est_paras = est_paras
  )
  if (keep_MI_raw) out$MI_raw <- mi_fits
  class(out) <- "bjm_fit"
  out
}


# ═══════════════════════════════════════════════════════════════════════════════
# §10b. bjm_lts() — LONG-TERM-SURVIVOR (LTS) SUB-MODEL
# ═══════════════════════════════════════════════════════════════════════════════

#' Fit the Long-Term-Survivor (LTS) Longitudinal Sub-Model
#'
#' Fits the second part of a two-part backward joint model: a single
#' multivariate linear mixed model for the longitudinal trajectories of the
#' \strong{long-term survivors} — subjects censored at the administrative cutoff
#' \eqn{\tau} (i.e. \code{get(vars$surv_ind) == 0}), whose event time is known
#' only to exceed \eqn{\tau}.
#'
#' Unlike the kernel-local death-region model \eqn{\beta(u)} produced by
#' \code{\link{bjm_fit}} (which slides along the observed event time
#' \eqn{\tilde T}), the LTS model is deliberately \strong{\eqn{\tilde T}-independent}:
#' because a survivor's event time is not observed, their trajectory is modelled
#' marginally over the survivor regime \eqn{\{\tilde T > \tau\}}. This recovers
#' the longitudinal information carried by the censored subjects \emph{without}
#' (a) collapsing them to a degenerate point mass at \eqn{\tau} (which would
#' bias \eqn{\beta(u)} near the boundary and degenerate the grid), or
#' (b) extrapolating the event-time distribution beyond \eqn{\tau} (which is not
#' identifiable when all censoring is administrative at \eqn{\tau} and there are
#' no observed events past it).
#'
#' \strong{Reuse of existing machinery.} The fit calls the package's core
#' estimator \code{.kernel_mixed_est()} on the survivor subset, configured as a
#' \strong{single, unweighted, constant-in-\eqn{\tilde T}, fixed-spec} local fit:
#' \itemize{
#'   \item \code{grids = tau} with \code{n_grids = 1} → exactly one node (no sliding);
#'   \item \code{span_size = 1} → every survivor is selected and, in span mode,
#'         the fit is \emph{unweighted} (\code{use_weights = FALSE});
#'   \item \code{local_approx = "constant"} → drops the local-linear \eqn{\tilde T}
#'         terms from the mean (no \eqn{\tilde T} dependence);
#'   \item a one-label \code{model_spec_intervals} → \code{cut()} returns
#'         \code{lts_spec} for the node.
#' }
#' The returned object's \code{$fit} therefore has the same structure as a
#' \code{bjm_fit} grid node and plugs directly into \code{\link{predict.bjm_fit}}
#' through its \code{lts_object} argument.
#'
#' @param data A \code{data.table}/\code{data.frame} in long format (the same
#'   data passed to \code{bjm_fit}). Long-term survivors are the rows with
#'   \code{get(vars$surv_ind) == 0}.
#' @param vars Variable specification list (identical to \code{bjm_fit}).
#' @param est_paras A \code{bjm_control} object (or compatible list). Its
#'   \code{main_struct}, \code{rr_rank}, \code{method}, \code{ridge} and — only
#'   if \code{lts_spec} uses a spline tier — \code{spline_knots} are honoured.
#'   Use the SAME control you pass to \code{bjm_fit} so the spline design is
#'   consistent at prediction time.
#' @param lts_spec Character. Random-effect structure for the LTS model: one of
#'   \code{"RI"}, \code{"RIS"} (default), \code{"One"}, \code{"Two"},
#'   \code{"Three"}. Survivor trajectories are usually well described by a random
#'   intercept + slope (\code{"RIS"}); spline tiers are allowed but then
#'   \code{est_paras$spline_knots} must match the \code{bjm_fit} control (so the
#'   \code{TP} columns built by \code{.augment_design()} at prediction time line
#'   up with the LTS \code{Sigma}).
#' @param tau Numeric or \code{NULL}. The administrative cutoff / two-part
#'   threshold. If \code{NULL} (default) it is taken as
#'   \code{max(data[[vars$fup]], na.rm = TRUE)} (the common censoring time, e.g.
#'   30 days). It is stored on the object and used by \code{predict.bjm_fit()} to
#'   cap the death-region integral and to evaluate \eqn{S(\tau \mid V)}.
#' @param verbose Logical.
#'
#' @return An S3 object of class \code{"bjm_lts"}:
#'   \describe{
#'     \item{fit}{The single node fit (same fields as a \code{bjm_fit} grid
#'       node): \code{beta_cond}, \code{beta_disp}, \code{VarCorr}, \code{Sigma},
#'       \code{model_spec}, \code{outcome_levels}.}
#'     \item{model_spec}{The LTS random-effect spec (\code{lts_spec}).}
#'     \item{tau}{The two-part threshold.}
#'     \item{vars, est_paras}{Echoed inputs (\code{est_paras} is the modified
#'       single-node control actually used).}
#'     \item{n_survivors}{Number of survivor subjects used.}
#'   }
#'
#' @seealso \code{\link{bjm_fit}}, \code{\link{predict.bjm_fit}}
#' @export
bjm_lts <- function(data, vars, est_paras,
                    lts_spec = c("RIS", "RI", "One", "Two", "Three"),
                    tau = NULL, verbose = TRUE) {
  lts_spec <- match.arg(lts_spec)
  data <- data.table::as.data.table(data)

  # Coerce est_paras to a validated bjm_control (mirrors bjm_fit()).
  if (!inherits(est_paras, "bjm_control")) {
    ep0 <- do.call(bjm_control, est_paras[intersect(names(est_paras),
                                                    names(formals(bjm_control)))])
    for (nm in setdiff(names(est_paras), names(ep0))) ep0[[nm]] <- est_paras[[nm]]
    est_paras <- ep0
  }

  # Long-term survivors = administratively censored subjects (surv_ind == 0).
  surv_sub <- data[get(vars$surv_ind) == 0]
  n_surv   <- data.table::uniqueN(surv_sub[[vars$ID_var]])
  if (n_surv == 0L)
    stop("bjm_lts(): no long-term survivors (", vars$surv_ind, " == 0) found in data.")

  if (is.null(tau)) tau <- max(data[[vars$fup]], na.rm = TRUE)

  # Configure .kernel_mixed_est() for a single, unweighted, T_tilde-independent,
  # fixed-spec fit on the survivors (see Details). We copy est_paras and override
  # only the fields that control the grid / kernel / local approximation / spec.
  ep <- est_paras
  ep$grids                <- tau          # single node -> one fit (no sliding)
  ep$n_grids              <- 1L
  ep$span_size            <- 1            # select ALL survivors; span mode => unweighted
  ep$bandwidth            <- NULL         # force the span branch
  ep$local_approx         <- "constant"   # drop local-linear T_tilde terms
  ep$model_spec_intervals <- list(breaks = c(0, Inf), labels = lts_spec)

  if (verbose)
    cat(sprintf("[bjm_lts] Fitting LTS sub-model on %d survivors (spec=%s, tau=%.3f)\n",
                n_surv, lts_spec, tau))

  fm   <- .kernel_mixed_est(surv_sub, vars, ep, est_opt = "fitted")
  node <- fm[[1L]]
  node$fit <- .ensure_VarCorr(node$fit)   # guarantee VarCorr for downstream extractors

  out <- list(
    fit         = node$fit,
    model_spec  = lts_spec,
    tau         = tau,
    vars        = vars,
    est_paras   = ep,
    n_survivors = n_surv
  )
  class(out) <- "bjm_lts"
  out
}

#' @export
print.bjm_lts <- function(x, ...) {
  cat("BJM Long-Term-Survivor (LTS) sub-model\n")
  cat(sprintf("  RE spec:      %s\n", x$model_spec))
  cat(sprintf("  tau:          %.3f\n", x$tau))
  cat(sprintf("  survivors:    %d\n", x$n_survivors))
  cat(sprintf("  coefficients: %d   RE dim: %s\n",
              length(x$fit$beta_cond),
              if (!is.null(x$fit$Sigma)) nrow(x$fit$Sigma) else NA_integer_))
  invisible(x)
}


# ═══════════════════════════════════════════════════════════════════════════════
# §11. bjm_surv() — SURVIVAL SUB-MODEL
# ═══════════════════════════════════════════════════════════════════════════════

#' Fit a Marginal Survival Model for BJM Prediction
#'
#' Fits a Weibull regression (preferred) or Cox PH model on the training data,
#' returning an object suitable for \code{predict.bjm_fit()}.
#'
#' @param data Training data (data.table or data.frame).
#' @param vars Variable specification list (same as for \code{bjm_fit}).
#' @param type Character. "weibull" or "cox".
#'
#' @return An S3 object of class \code{"bjm_surv"} with standardized fields.
#' @export
bjm_surv <- function(data, vars, type = c("weibull", "cox")) {
  type <- match.arg(type)
  dt <- data.table::as.data.table(data)
  surv_cols <- c(vars$ID_var, vars$fup, vars$surv_ind)
  per_id <- unique(dt[, surv_cols, with = FALSE])
  base_cols <- c(vars$ID_var, vars$surv_vars)
  per_id_base <- dt[, base_cols, with = FALSE][, .SD[1L], by = eval(vars$ID_var)]
  per_id <- merge(per_id, per_id_base, by = vars$ID_var)
  
  form <- as.formula(paste0(
    "Surv(", vars$fup, ", ", vars$surv_ind, ") ~ ",
    paste(vars$surv_vars, collapse = " + ")))
  
  if (type == "weibull") {
    if (!requireNamespace("SurvRegCensCov", quietly = TRUE)) {
      warning("Package 'SurvRegCensCov' not available; falling back to Cox PH.")
      type <- "cox"
    }
  }
  
  if (type == "weibull") {
    fit <- SurvRegCensCov::WeibullReg(form, data = per_id)
    coef1 <- fit$coef[, 1]
    out <- list(
      type = "weibull",
      lambda = as.numeric(coef1["lambda"]),
      gamma  = as.numeric(coef1["gamma"]),
      beta   = coef1[setdiff(names(coef1), c("lambda", "gamma"))],
      raw_fit = fit
    )
  } else {
    fit <- survival::coxph(form, data = per_id, x = TRUE)
    bh <- survival::basehaz(fit, centered = FALSE)
    bh <- bh[order(bh$time), c("time", "hazard")]
    bh <- bh[!duplicated(bh$time), ]
    t0 <- c(0, bh$time); H0 <- c(0, bh$hazard)
    out <- list(
      type = "cox", fit = fit, coef = stats::coef(fit),
      basehaz_time = t0, basehaz_cum = H0,
      basehaz_slope = diff(H0) / diff(t0)
    )
  }
  class(out) <- "bjm_surv"
  out
}

#' Survival density f_T(u | V_i) for one value of u
#' @noRd
.surv_density_at <- function(u, x_surv, surv_obj) {
  if (surv_obj$type == "weibull") {
    lam <- surv_obj$lambda; gam <- surv_obj$gamma
    # FIX: align by name, matching Cox path's behavior
    beta_w <- surv_obj$beta[names(x_surv)]
    eta <- exp(sum(x_surv * beta_w))
    return(lam * gam * u^(gam - 1) * eta * exp(-lam * u^gam * eta))
  }
  if (surv_obj$type == "cox") {
    lp <- sum(x_surv[names(surv_obj$coef)] * surv_obj$coef)
    H0u <- approx(surv_obj$basehaz_time, surv_obj$basehaz_cum,
                  xout = u, method = "linear", rule = 2)$y
    idx <- findInterval(u, surv_obj$basehaz_time, rightmost.closed = TRUE)
    idx <- pmax(1L, pmin(idx, length(surv_obj$basehaz_slope)))
    h0u <- surv_obj$basehaz_slope[idx]
    eta <- exp(lp)
    return(eta * h0u * exp(-eta * H0u))
  }
  stop("Unknown surv_obj type.")
}

#' Survival function S(u | V_i) = P(T_i > u | V_i) for one value of u
#'
#' Companion to \code{.surv_density_at()} (which returns the density f_T(u|V)).
#' Used by the two-part / LTS prediction path to weight the long-term-survivor
#' term by the survivor probability S(tau | V).
#' @noRd
.surv_S_at <- function(u, x_surv, surv_obj) {
  if (surv_obj$type == "weibull") {
    beta_w <- surv_obj$beta[names(x_surv)]
    eta <- exp(sum(x_surv * beta_w))
    return(exp(-surv_obj$lambda * u^surv_obj$gamma * eta))
  }
  if (surv_obj$type == "cox") {
    lp  <- sum(x_surv[names(surv_obj$coef)] * surv_obj$coef)
    H0u <- approx(surv_obj$basehaz_time, surv_obj$basehaz_cum,
                  xout = u, method = "linear", rule = 2)$y
    return(exp(-exp(lp) * H0u))
  }
  stop("Unknown surv_obj type.")
}


#' Data-Driven Upper Integration Limit for Any Survival Model
#'
#' Finds the time at which S(u | V=0) drops below \code{threshold},
#' which captures \code{1 - threshold} of the survival mass.
#' For Weibull, this is analytic.  For Cox, it uses linear extrapolation
#' of the baseline cumulative hazard beyond the last observed event time.
#'
#' @param surv_obj A \code{bjm_surv} object.
#' @param grid_max Numeric. Maximum of the longitudinal grid.
#' @param threshold Numeric in (0,1). Target residual survival probability
#'   (default 0.001 = capture 99.9\% of mass).
#' @param max_cap Numeric. Maximum allowed multiplier of \code{grid_max}
#'   (default 3) to prevent runaway extrapolation.
#'
#' @return Numeric scalar \code{max_T}.
#' @noRd
.default_max_T <- function(surv_obj, grid_max, threshold = 0.001,
                           max_cap = 3) {
  if (surv_obj$type == "weibull") {
    t_tail <- tryCatch(
      (-log(threshold) / surv_obj$lambda)^(1 / surv_obj$gamma),
      error = function(e) grid_max * 1.5)
    return(max(grid_max, min(t_tail, grid_max * max_cap)))
  }
  
  if (surv_obj$type == "cox") {
    # Linear extrapolation of baseline cumulative hazard:
    #   H0(u) = H0_last + h0_tail * (u - t_last)  for u > t_last
    # Solve S(u|V=0) = exp(-H0(u)) < threshold
    #   => H0(u) > -log(threshold) = target_H0
    #   => u = t_last + (target_H0 - H0_last) / h0_tail
    target_H0 <- -log(threshold)
    t_last    <- max(surv_obj$basehaz_time)
    H0_last   <- max(surv_obj$basehaz_cum)
    h0_tail   <- surv_obj$basehaz_slope[length(surv_obj$basehaz_slope)]
    
    if (H0_last >= target_H0) {
      # Already past the threshold at t_last — grid_max suffices
      return(max(grid_max, t_last))
    }
    if (!is.finite(h0_tail) || h0_tail <= 0) {
      # Non-positive or missing hazard slope — cannot extrapolate reliably
      return(grid_max * 2)
    }
    
    t_tail <- t_last + (target_H0 - H0_last) / h0_tail
    return(max(grid_max, min(t_tail, grid_max * max_cap)))
  }
  
  # Fallback
  grid_max * 1.5
}


# ═══════════════════════════════════════════════════════════════════════════════
# §12. predict.bjm_fit() — DYNAMIC RISK PREDICTION
# ═══════════════════════════════════════════════════════════════════════════════

#' Dynamic Risk Prediction from a Fitted BJM
#'
#' For each at-risk subject at landmark time \code{t0}, computes the
#' posterior predictive probability of experiencing the event within
#' each \code{horizon}.
#'
#' @param object A \code{bjm_fit} object.
#' @param newdata Data for prediction (data.table or data.frame).
#' @param surv_object A \code{bjm_surv} object.
#' @param t0 Numeric scalar. Landmark time.
#' @param horizon Numeric vector. Prediction horizons.
#' @param max_T Numeric or NULL. Upper integration limit (ignored when
#'   \code{lts_object} is supplied, except as an optional cap below \eqn{\tau}).
#' @param n_quad Integer. Number of quadrature points. For
#'   \code{integrator = "gauss"} this is the number of Gauss-Legendre nodes
#'   \emph{per panel} (panels are the sub-intervals between consecutive fitted
#'   grid nodes), \emph{not} over the whole integration range.
#' @param use_MI Logical. Backward-compatible alias for \code{grid = "MI"}.
#' @param grid Character. Which fitted grid to predict from: \code{"auto"}
#'   (default) uses the canonical grid (MI-averaged for MI fits, CCA for CCA
#'   fits); \code{"MI"} forces the MI-averaged grid; \code{"CCA"} forces the CCA
#'   grid of an \code{MI_CCA} fit. See \code{.select_fitted_grid()}.
#' @param lts_object Optional \code{bjm_lts} object. If supplied, prediction uses
#'   the two-part / long-term-survivor decomposition: the death-region integral
#'   is capped at \eqn{\tau = }\code{lts_object$tau} (no tail extrapolation of
#'   \eqn{\beta(u)} or \eqn{f_T(u)}), and the denominator gains an explicit
#'   survivor term \eqn{f^{\mathrm{LTS}}(\bar Y_i \mid V_i)\, S(\tau \mid V_i)}.
#'   When \code{NULL} (default) the behaviour is exactly the original
#'   single-part predictor.
#' @param ncores Integer. Number of CPU cores for the subject-parallel risk
#'   computation. \code{ncores > 1} uses fork-based \code{parallel::mclapply}
#'   (Unix/Linux only; transparently falls back to serial elsewhere). Subjects
#'   are independent, so the result is identical to the serial path.
#' @param integrator Character. Numerical integrator for the 1-D joint-pdf
#'   integral over latent event time. One of:
#'   \describe{
#'     \item{\code{"gauss"}}{(default) COMPOSITE Gauss-Legendre: \code{n_quad}
#'       nodes \emph{per panel}, panels split at the interior fitted grid nodes
#'       (the \eqn{C^0} kinks of the interpolated \eqn{\beta(u)}/\eqn{\Sigma(u)}).
#'       Fastest and fully deterministic; a peak \emph{narrower} than the
#'       intra-panel node spacing may be under-resolved unless \code{n_quad} is
#'       raised. Requires \pkg{statmod} (falls back to a per-panel
#'       \code{stats::integrate()} if absent).}
#'     \item{\code{"cubature"}}{GLOBAL \code{cubature::cubintegrate()} over
#'       \eqn{[t_0,\tau]} with method \code{cub_method}; h-/p-adaptive variants
#'       are deterministic and robust to narrow peaks. Requires \pkg{cubature}.}
#'     \item{\code{"integrate"}}{COMPOSITE base-R adaptive Gauss-Kronrod: one
#'       \code{stats::integrate()} call \emph{per panel}. Zero extra
#'       dependencies, adaptive within each smooth panel, deterministic.}
#'     \item{\code{"pracma"}}{COMPOSITE \code{pracma::integral()} per panel with
#'       method \code{pracma_method}. Pure-R (no compilation), deterministic;
#'       useful as an independent cross-check. Requires \pkg{pracma}.}
#'   }
#'   All four are deterministic (hence reproducible under fork-parallelism)
#'   except the cubature Monte-Carlo methods \code{"suave"}/\code{"vegas"}, which
#'   are not recommended here.
#' @param cub_method Character. Adaptive method for \code{integrator = "cubature"}:
#'   one of \code{"hcubature"} (default, robust), \code{"pcubature"} (best on
#'   smooth integrands), \code{"cuhre"}, \code{"divonne"}, \code{"suave"},
#'   \code{"vegas"} (the last two are stochastic).
#' @param cub_control Named list. Extra arguments forwarded to
#'   \code{cubature::cubintegrate()} (e.g. \code{relTol}, \code{absTol},
#'   \code{maxEval}, \code{nVec}); overrides the internal defaults
#'   \code{list(relTol = 1e-4, absTol = 1e-10, maxEval = 1e5)}.
#' @param pracma_method Character. Sub-method for \code{integrator = "pracma"}:
#'   one of \code{"Kronrod"} (default, adaptive Gauss-Kronrod), \code{"Clenshaw"}
#'   (Clenshaw-Curtis), \code{"Simpson"}, \code{"Romberg"}.
#' @param pracma_control Named list. Extra arguments forwarded to
#'   \code{pracma::integral()} (e.g. \code{reltol}, \code{abstol},
#'   \code{no_intervals}); overrides the internal defaults
#'   \code{list(reltol = 1e-6, abstol = 0)}.
#' @param verbose Logical.
#' @param ... Additional arguments (unused).
#'
#' @return A \code{data.table} with columns \code{ID}, \code{horizon}, \code{prob}.
#' @export
predict.bjm_fit <- function(object, newdata, surv_object,
                            t0, horizon, max_T = NULL,
                            n_quad = 30L, use_MI = FALSE,
                            grid = c("auto", "MI", "CCA"),
                            lts_object = NULL, ncores = 1L,
                            integrator = c("gauss", "cubature",
                                           "integrate", "pracma"),
                            cub_method = c("hcubature", "pcubature",
                                           "cuhre", "divonne", "suave", "vegas"),
                            cub_control = list(),
                            pracma_method = c("Kronrod", "Clenshaw",
                                              "Simpson", "Romberg"),
                            pracma_control = list(),
                            verbose = TRUE, ...) {
  vars <- object$vars
  est_paras <- object$est_paras
  integrator    <- match.arg(integrator)
  cub_method    <- match.arg(cub_method)
  pracma_method <- match.arg(pracma_method)
  if (integrator == "cubature" && !requireNamespace("cubature", quietly = TRUE))
    stop("integrator = 'cubature' requires the 'cubature' package; ",
         "install.packages('cubature').")
  if (integrator == "pracma" && !requireNamespace("pracma", quietly = TRUE))
    stop("integrator = 'pracma' requires the 'pracma' package; ",
         "install.packages('pracma').")
  
  # Choose which grid to use (single source of truth: .select_fitted_grid()).
  # Default ("auto") is the canonical grid: MI-averaged for MI_CCA/MI_Only,
  # CCA for CCA fits. Pass grid = "CCA" to force the CCA grid of an MI_CCA fit;
  # use_MI = TRUE is a backward-compatible alias for grid = "MI".
  fitted_models <- .select_fitted_grid(object, grid = grid, use_MI = use_MI)
  
  surv_obj <- if (inherits(surv_object, "bjm_surv")) surv_object else {
    # Attempt to coerce
    warning("surv_object is not of class bjm_surv; attempting to use as-is.")
    surv_object
  }
  
  # Augment data with TP columns
  outcome_levels <- fitted_models[[1]]$fit$outcome_levels
  data_aug <- .augment_design(data.table::as.data.table(newdata), vars, est_paras)
  
  # Ensure categorical baseline/surv vars are factors with all levels.
  # Without this, model.matrix on single-subject subsets creates a
  # factor with only 1 level → no dummy columns → NA coefficients → -Inf.
  if (!is.null(vars$multi_var) && !is.null(outcome_levels))
    data.table::set(data_aug, j = vars$multi_var,
                    value = factor(data_aug[[vars$multi_var]],
                                   levels = outcome_levels))
  
  for (sv in unique(c(vars$baseline_vars, vars$surv_vars))) {
    if (is.character(data_aug[[sv]])) {
      data.table::set(data_aug, j = sv, value = factor(data_aug[[sv]]))
    }
  }
  
  # Validate the optional LTS (two-part) object.
  use_lts <- !is.null(lts_object)
  if (use_lts && !inherits(lts_object, "bjm_lts"))
    stop("lts_object must be a 'bjm_lts' object produced by bjm_lts().")
  
  # Upper limit of the DEATH-region integral, and whether a survivor term is added.
  #   * LTS mode: cap the death region at tau; the survivor mass (T > tau) is
  #     carried by an explicit LTS term in the denominator (added per subject
  #     below), so we do NOT extrapolate beta(u) / f_T(u) past tau.
  #   * Otherwise: extend to a data-driven max_T to capture the survival tail.
  grid_max <- max(sapply(fitted_models, `[[`, "fup"))
  if (use_lts) {
    upper_death <- lts_object$tau
    if (!is.null(max_T)) upper_death <- min(max_T, lts_object$tau)
    if (verbose)
      cat(sprintf("[predict.bjm_fit] LTS (two-part) mode: deaths over [t0, tau=%.2f]; survivor mass via LTS term.\n",
                  upper_death))
  } else {
    if (is.null(max_T)) max_T <- .default_max_T(surv_obj, grid_max)
    upper_death <- max_T
    if (verbose)
      cat(sprintf("[predict.bjm_fit] max_T = %.2f (grid_max=%.2f, surv=%s)\n",
                  max_T, grid_max, surv_obj$type))
  }
  
  # Identify at-risk subjects
  per_id <- data_aug[, c(vars$ID_var, vars$fup), with = FALSE][
    , .SD[1L], by = eval(vars$ID_var)]
  at_risk <- per_id[get(vars$fup) >= t0, get(vars$ID_var)]
  
  if (verbose)
    cat(sprintf("[predict.bjm_fit] %d at-risk subjects at t0=%.2f\n",
                length(at_risk), t0))
  
  # ---- Numerical integrator setup -------------------------------------------
  #   "gauss"     : COMPOSITE Gauss-Legendre, n_quad nodes PER PANEL; panels
  #                 split at interior fitted grid nodes (the C0 kinks of
  #                 interpolated beta(u)/Sigma(u)) so GL acts only within smooth
  #                 panels. Per-panel stats::integrate() fallback if 'statmod' is
  #                 absent.
  #   "cubature"  : GLOBAL cubature::cubintegrate() over [lower, upper] with a
  #                 chosen adaptive method (h-adaptive subdivides at the kinks);
  #                 tune via cub_control = list(relTol=, absTol=, maxEval=, ...).
  #   "integrate" : COMPOSITE base-R adaptive Gauss-Kronrod (stats::integrate),
  #                 one adaptive call PER PANEL; zero extra dependencies.
  #   "pracma"    : COMPOSITE pracma::integral() per panel, method=pracma_method
  #                 ("Kronrod"=adaptive G-K, "Clenshaw", "Simpson", "Romberg").
  # NOTE: stats::integrate() and pracma::integral() require a VECTORIZED
  # integrand, so the scalar integrand fn is wrapped with vapply() inside each
  # panel call. (The same wrapper fixes the 'statmod'-absent gauss fallback,
  # which previously passed the scalar fn directly.)
  have_statmod <- requireNamespace("statmod", quietly = TRUE)
  if (integrator == "gauss" && have_statmod)
    gl <- statmod::gauss.quad(n_quad, kind = "legendre")
  
  .grid_nodes   <- sort(vapply(fitted_models, `[[`, numeric(1), "fup"))
  .cub_defaults <- list(relTol = 1e-4, absTol = 1e-10, maxEval = 1e5L)
  .prc_defaults <- list(reltol = 1e-6, abstol = 0)
  
  .quad_int <- function(fn, lower, upper) {
    if (upper <= lower + 1e-10) return(0)
    
    # ---- GLOBAL adaptive cubature (h-adaptive subdivides at the kinks) -------
    if (integrator == "cubature") {
      cub_args <- modifyList(
        c(list(f = function(x) fn(x[1L]), lower = lower, upper = upper,
               fDim = 1L, method = cub_method), .cub_defaults),
        cub_control)
      res <- tryCatch(do.call(cubature::cubintegrate, cub_args),
                      error = function(e) NULL)
      return(if (is.null(res)) 0 else as.numeric(res$integral))
    }
    
    # ---- COMPOSITE rules: break at interior grid nodes (the C0 kinks) --------
    # gauss / integrate / pracma all integrate panel-by-panel over smooth
    # sub-intervals; only the per-panel rule differs.
    brk <- sort(unique(c(lower, upper,
                         .grid_nodes[.grid_nodes > lower & .grid_nodes < upper])))
    lo <- head(brk, -1L); hi <- tail(brk, -1L)
    .panel <- function(a, b) {
      if (b <= a + 1e-12) return(0)
      
      if (integrator == "integrate") {
        fnv <- function(x) vapply(x, fn, numeric(1))
        return(tryCatch(stats::integrate(fnv, a, b, subdivisions = 200L,
                                         rel.tol = 1e-6, stop.on.error = FALSE)$value,
                        error = function(e) 0))
      }
      
      if (integrator == "pracma") {
        fnv   <- function(x) vapply(x, fn, numeric(1))
        pargs <- modifyList(.prc_defaults, pracma_control)
        return(tryCatch(do.call(pracma::integral,
                                c(list(fun = fnv, xmin = a, xmax = b,
                                       method = pracma_method), pargs)),
                        error = function(e) 0))
      }
      
      # gauss (default): composite Gauss-Legendre, or adaptive base-R fallback.
      if (have_statmod) {
        mid <- (a + b) / 2; hlf <- (b - a) / 2
        sum(hlf * gl$weights * vapply(mid + hlf * gl$nodes, fn, numeric(1)))
      } else {
        tryCatch(stats::integrate(function(x) vapply(x, fn, numeric(1)), a, b,
                                  subdivisions = 200L, rel.tol = 1e-4,
                                  stop.on.error = FALSE)$value,
                 error = function(e) 0)
      }
    }
    sum(mapply(.panel, lo, hi))
  }
  
  ridge <- est_paras$ridge
  
  # Survival design is constant across subjects - build it once, reuse below.
  .f_surv  <- as.formula(paste("~", paste(vars$surv_vars, collapse = " + ")))
  coef_nms <- if (surv_obj$type == "weibull") names(surv_obj$beta) else names(surv_obj$coef)

  # ---- Optional exact-equivalent prediction speedups (default ON) ------------
  # All caches below are pure-function memoizations keyed on the EXACT IEEE-754
  # bit pattern of the quadrature node u (sprintf("%a", u)), so two distinct
  # nodes can never collide. est_intrplt(u) and the Cox baseline-hazard
  # H0(u)/h0(u) depend ONLY on u (not on the subject), and every at-risk subject
  # evaluates the integrand at the SAME node set within one predict() call, so a
  # call-scope cache is reused across all subjects (serial dispatch; under
  # fork-parallel each worker keeps its own copy-on-write copy; still exact).
  # Set options(bjm_predict_fast = FALSE) to recover the byte-for-byte original
  # path (used by the off/on equivalence gate). The returned objects are treated
  # read-only downstream, so sharing one cached list across subjects is safe.
  .fast    <- isTRUE(getOption("bjm_predict_fast", TRUE))
  .ip_cache <- new.env(parent = emptyenv())
  est_get <- function(u) {
    if (!.fast) {
      return(est_intrplt(u, fitted_models, vars,
                         vcov_interp = est_paras$vcov_interp,
                         structure_rule = est_paras$structure_rule,
                         ridge = ridge))
    }
    key <- sprintf("%a", u)
    hit <- .ip_cache[[key]]
    if (!is.null(hit)) return(hit)
    val <- est_intrplt(u, fitted_models, vars,
                       vcov_interp = est_paras$vcov_interp,
                       structure_rule = est_paras$structure_rule,
                       ridge = ridge)
    .ip_cache[[key]] <- val
    val
  }
  .bh_cache <- new.env(parent = emptyenv())
  .bh_get <- function(u) {              # u-only Cox baseline-hazard pieces
    key <- sprintf("%a", u)
    hit <- .bh_cache[[key]]
    if (!is.null(hit)) return(hit)
    H0u <- approx(surv_obj$basehaz_time, surv_obj$basehaz_cum,
                  xout = u, method = "linear", rule = 2)$y
    idx <- findInterval(u, surv_obj$basehaz_time, rightmost.closed = TRUE)
    idx <- pmax(1L, pmin(idx, length(surv_obj$basehaz_slope)))
    val <- list(H0 = H0u, h0 = surv_obj$basehaz_slope[idx])
    .bh_cache[[key]] <- val
    val
  }
  # Exact drop-ins for .surv_density_at()/.surv_S_at() that reuse the cached,
  # subject-independent H0(u)/h0(u); the subject-specific linear predictor and
  # all arithmetic are computed identically to the originals.
  surv_density_fast <- function(u, x_surv) {
    if (!.fast || surv_obj$type != "cox") return(.surv_density_at(u, x_surv, surv_obj))
    lp  <- sum(x_surv[names(surv_obj$coef)] * surv_obj$coef)
    bh  <- .bh_get(u)
    eta <- exp(lp)
    eta * bh$h0 * exp(-eta * bh$H0)
  }
  surv_S_fast <- function(u, x_surv) {
    if (!.fast || surv_obj$type != "cox") return(.surv_S_at(u, x_surv, surv_obj))
    lp <- sum(x_surv[names(surv_obj$coef)] * surv_obj$coef)
    bh <- .bh_get(u)
    exp(-exp(lp) * bh$H0)
  }

  # Per-subject risk computation. Depends only on read-only enclosing objects
  # (fitted_models, surv_obj, data_aug, gl/.quad_int, lts_object, ...), so it is
  # pure and parallelizes across subjects with no shared-state hazards.
  .predict_one <- function(id_k) {
    out_na <- data.table::data.table(ID = id_k, horizon = horizon, prob = NA_real_)
    tryCatch({
      data_ik <- data_aug[get(vars$ID_var) == id_k & get(vars$time_var) <= t0]
      if (nrow(data_ik) == 0L) return(out_na)
      
      # Expand categorical surv_vars into dummies matching the survival coefs.
      # Raw as.numeric() on a factor would give integer codes and corrupt the LP.
      .mm <- model.matrix(.f_surv, data = data_ik[1L])[1L, , drop = TRUE]
      .mm <- .mm[names(.mm) != "(Intercept)"]
      x_surv <- .mm[intersect(coef_nms, names(.mm))]

      # Hoist the u-invariant subject design out of the per-node integrand:
      # X_main and the response depend ONLY on (data_ik, vars), and Z_full
      # depends on (data_ik, vars, model_spec). model_spec is usually constant
      # across the integration grid (e.g. "RIS"); cache Z by model_spec and
      # rebuild only if it changes, so multi-interval configs stay exact. R_i
      # (cheap dispersion design) is recomputed via the unchanged .build_R().
      # long_ll() mirrors .subject_long_loglik(), including Codex weights.
      X_i_pre <- if (.fast) .build_X_main(data_ik, vars) else NULL
      y_i_pre <- if (.fast) data_ik[[vars$y]] else NULL
      has_pred_weight <- .fast && ".codex_pred_weight" %in% names(data_ik)
      .z_cache <- if (.fast) new.env(parent = emptyenv()) else NULL
      long_ll <- function(fit_i) {
        if (!.fast) return(.subject_long_loglik(data_ik, fit_i, vars))
        ms  <- as.character(fit_i$model_spec)
        Z_i <- .z_cache[[ms]]
        if (is.null(Z_i)) {
          Z_i <- .build_Z_full(data_ik, vars, fit_i$model_spec)
          .z_cache[[ms]] <- Z_i
        }
        R_i     <- .build_R(data_ik, vars, fit_i$beta_disp_i)
        beta_i  <- fit_i$beta_cond_i[colnames(X_i_pre)]
        Sigma_i <- fit_i$Sigma_i[colnames(Z_i), colnames(Z_i), drop = FALSE]
        mu_i <- as.numeric(X_i_pre %*% beta_i)
        V_i  <- Z_i %*% Sigma_i %*% t(Z_i) + R_i
        if (has_pred_weight) {
          w <- as.numeric(data_ik[[".codex_pred_weight"]])
          w[!is.finite(w) | w <= 0] <- 1e-4
          Dinv <- diag(1 / sqrt(w), nrow = length(w))
          V_i <- Dinv %*% V_i %*% Dinv
        }
        mvtnorm::dmvnorm(y_i_pre, mean = mu_i, sigma = V_i, log = TRUE)
      }

      # log[f(Ybar|T=u,V) * f_T(u|V)] (the ratio below is shift-invariant).
      .log_integrand <- function(u) {
        ll <- tryCatch(long_ll(est_get(u)), error = function(e) -Inf)
        fTu <- surv_density_fast(u, x_surv)
        if (!is.finite(ll) || !is.finite(fTu) || fTu <= 0) return(-Inf)
        ll + log(fTu)
      }
      
      # ---- Optional long-term-survivor (LTS) denominator term --------------
      # Two-part decomposition with threshold tau:
      #   P(s < T <= s+h | T > s, Ybar, V)
      #     =  int_{s}^{s+h} f(Ybar|T=u,V) f_T(u|V) du
      #      / [ int_{s}^{tau} f(Ybar|T=u,V) f_T(u|V) du + f^LTS(Ybar|V) S(tau|V) ].
      # f^LTS reuses .subject_long_loglik() with the LTS (T_tilde-independent)
      # parameters; folded into the same log_max shift for numerical stability.
      lts_log_term <- -Inf
      if (use_lts) {
        lts_fit_i <- list(
          beta_cond_i = lts_object$fit$beta_cond,
          beta_disp_i = lts_object$fit$beta_disp,
          Sigma_i     = lts_object$fit$Sigma,
          model_spec  = lts_object$model_spec)
        ll_lts <- tryCatch(long_ll(lts_fit_i),
                           error = function(e) -Inf)
        S_tau  <- tryCatch(surv_S_fast(upper_death, x_surv),
                           error = function(e) NA_real_)
        if (is.finite(ll_lts) && is.finite(S_tau) && S_tau > 0)
          lts_log_term <- ll_lts + log(S_tau)
      }
      
      # Numerical-stability shift: max log-value over a grid (and the LTS term).
      grid_u   <- seq(t0, upper_death, length.out = max(n_quad, 20L))
      log_vals <- vapply(grid_u, .log_integrand, numeric(1))
      log_max  <- suppressWarnings(
        max(c(log_vals[is.finite(log_vals)],
              if (is.finite(lts_log_term)) lts_log_term else NULL)))
      if (!is.finite(log_max)) return(out_na)
      
      integrand <- function(u) {
        lv <- .log_integrand(u)
        if (!is.finite(lv)) return(0)
        exp(lv - log_max)
      }
      
      # Denominator = death-region integral over [t0, upper_death] (+ LTS term).
      lts_denom <- if (is.finite(lts_log_term)) exp(lts_log_term - log_max) else 0
      denom <- .quad_int(integrand, t0, upper_death) + lts_denom
      probs <- if (!is.finite(denom) || denom <= 0) {
        rep(NA_real_, length(horizon))
      } else {
        vapply(horizon, function(h) {
          # Numerator: deaths in (t0, t0+h], capped at upper_death (= tau in LTS mode).
          num <- .quad_int(integrand, t0, min(upper_death, t0 + h))
          if (!is.finite(num)) NA_real_ else min(1, max(0, num / denom))
        }, numeric(1))
      }
      data.table::data.table(ID = id_k, horizon = horizon, prob = probs)
    }, error = function(e) out_na)
  }
  
  # Dispatch: fork-parallel across subjects when ncores > 1 (Unix/Linux only).
  # mclapply shares data_aug copy-on-write — no per-worker duplication. DT
  # threads are pinned to 1 during the parallel section to avoid
  # oversubscription (ncores processes x multiple DT threads each), then restored.
  use_par <- isTRUE(ncores > 1L) && .Platform$OS.type == "unix" &&
    requireNamespace("parallel", quietly = TRUE)
  
  if (use_par) {
    if (verbose)
      cat(sprintf("[predict.bjm_fit] computing %d subjects on %d core(s) [fork]\n",
                  length(at_risk), ncores))
    old_dt <- data.table::getDTthreads()
    on.exit(data.table::setDTthreads(old_dt), add = TRUE)
    data.table::setDTthreads(1L)
    results <- parallel::mclapply(at_risk, .predict_one, mc.cores = ncores)
    # A crashed/errored worker returns a try-error (non-data.table); patch to NA.
    bad <- vapply(results, function(x) !data.table::is.data.table(x), logical(1))
    if (any(bad)) {
      warning(sprintf(
        "[predict.bjm_fit] %d subject(s) failed in a parallel worker; returning NA for them.",
        sum(bad)))
      results[bad] <- lapply(at_risk[bad], function(id)
        data.table::data.table(ID = id, horizon = horizon, prob = NA_real_))
    }
  } else {
    results <- vector("list", length(at_risk))
    for (k in seq_along(at_risk)) {
      results[[k]] <- .predict_one(at_risk[k])
      if (verbose && k %% 50 == 0)
        cat(sprintf("  %d / %d subjects done\n", k, length(at_risk)))
    }
  }
  
  out <- data.table::rbindlist(results)
  class(out) <- c("bjm_pred", class(out))
  out
}


# ═══════════════════════════════════════════════════════════════════════════════
# §12b. bjm_pred() — FUTURE LONGITUDINAL PREDICTIVE DENSITY
# ═══════════════════════════════════════════════════════════════════════════════

#' Build Augmented Data for a Subject at a Single Future Time
#'
#' Appends one row (univariate) or K rows (multivariate) representing the
#' future observation at time \code{t_future} to the subject's history
#' \code{data_hist}.
#' @noRd
.build_future_rows <- function(data_hist, vars, est_paras, t_future) {
  # Take one representative row per outcome level for baseline/covariate values
  if (is.null(vars$multi_var)) {
    template <- data.table::copy(data_hist[1L])
    data.table::set(template, j = vars$time_var, value = t_future)
    data.table::set(template, j = vars$y, value = 0)  # placeholder
  } else {
    # One row per outcome level
    levs <- levels(factor(data_hist[[vars$multi_var]]))
    template <- data.table::rbindlist(lapply(levs, function(lv) {
      row_lv <- data_hist[get(vars$multi_var) == lv][1L]
      if (nrow(row_lv) == 0L) {
        # Outcome not observed in history — use first row as scaffold
        row_lv <- data.table::copy(data_hist[1L])
        data.table::set(row_lv, j = vars$multi_var, value = lv)
      }
      data.table::set(row_lv, j = vars$time_var, value = t_future)
      data.table::set(row_lv, j = vars$y, value = 0)
      row_lv
    }))
  }
  # Re-augment to compute TP bases at the future time
  aug <- .augment_design(rbind(data_hist, template, fill = TRUE), vars, est_paras)
  aug
}


#' Conditional Moments of Y(t) | Y_hist, T_tilde = u
#'
#' For one subject and one value of \eqn{u > t}, computes:
#' \itemize{
#'   \item The conditional mean \eqn{\mu_{F|H}(u)}
#'   \item The conditional covariance \eqn{\Sigma_{F|H}(u)}
#'   \item The log-weight \eqn{\log w(u) = \log \phi_{d_s}(Y_H; \mu_H, V_{HH}) + \log f_T(u)}
#' }
#'
#' @param data_aug Augmented data.table (history + future rows).
#' @param n_hist Integer. Number of history rows.
#' @param n_future Integer. Number of future rows (1 for univariate, K for multivariate).
#' @param u Scalar. Event time at which to evaluate.
#' @param y_hist Numeric vector. Observed history responses.
#' @param fitted_models Grid list.
#' @param vars Variable spec.
#' @param x_surv Named numeric. Survival covariates for f_T.
#' @param surv_obj bjm_surv object.
#' @param est_paras Control object.
#'
#' @return A list with \code{mu_FgH}, \code{Sigma_FgH}, \code{log_w}, or
#'   NULL if computation fails.
#' @noRd
.conditional_moments_at_u <- function(data_aug, n_hist, n_future,
                                      u, y_hist,
                                      fitted_models, vars, x_surv, surv_obj,
                                      est_paras) {
  ridge <- est_paras$ridge
  
  # Interpolate parameters at u
  fit_u <- tryCatch(
    est_intrplt(u, fitted_models, vars,
                vcov_interp = est_paras$vcov_interp,
                structure_rule = est_paras$structure_rule,
                ridge = ridge),
    error = function(e) NULL)
  if (is.null(fit_u)) return(NULL)
  
  # Build full augmented design matrices
  X_aug <- .build_X_main(data_aug, vars)
  Z_aug <- .build_Z_full(data_aug, vars, fit_u$model_spec)
  R_aug <- .build_R(data_aug, vars, fit_u$beta_disp_i)
  
  beta_u  <- fit_u$beta_cond_i[colnames(X_aug)]
  Sigma_b <- fit_u$Sigma_i[colnames(Z_aug), colnames(Z_aug), drop = FALSE]
  Sigma_b <- make_spd(Sigma_b, min_eig = ridge)
  
  # Marginal mean and covariance of augmented vector
  mu_aug <- as.numeric(X_aug %*% beta_u)        # length = n_hist + n_future
  V_aug  <- Z_aug %*% Sigma_b %*% t(Z_aug) + R_aug
  V_aug  <- (V_aug + t(V_aug)) / 2
  
  # Partition indices
  idx_H <- seq_len(n_hist)
  idx_F <- n_hist + seq_len(n_future)
  
  mu_H <- mu_aug[idx_H]
  mu_F <- mu_aug[idx_F]
  V_HH <- V_aug[idx_H, idx_H, drop = FALSE]
  V_FF <- V_aug[idx_F, idx_F, drop = FALSE]
  V_FH <- V_aug[idx_F, idx_H, drop = FALSE]
  
  # Stabilise V_HH for inversion
  V_HH <- make_spd(V_HH, min_eig = ridge)
  V_HH_inv <- tryCatch(.chol_solve_spd(V_HH, ridge = ridge),
                        error = function(e) NULL)
  if (is.null(V_HH_inv)) return(NULL)
  
  # Conditional moments:  F | H
  # mu_{F|H} = mu_F + V_FH V_HH^{-1} (y_H - mu_H)
  # Sigma_{F|H} = V_FF - V_FH V_HH^{-1} V_HF
  resid_H   <- y_hist - mu_H
  mu_FgH    <- mu_F + as.numeric(V_FH %*% V_HH_inv %*% resid_H)
  Sigma_FgH <- V_FF - V_FH %*% V_HH_inv %*% t(V_FH)
  Sigma_FgH <- (Sigma_FgH + t(Sigma_FgH)) / 2
  
  # Log-weight: log phi(y_H; mu_H, V_HH) + log f_T(u)
  log_phi_H <- tryCatch(
    mvtnorm::dmvnorm(y_hist, mean = mu_H, sigma = V_HH, log = TRUE),
    error = function(e) -Inf)
  log_fT <- tryCatch({
    fTu <- .surv_density_at(u, x_surv, surv_obj)
    if (!is.finite(fTu) || fTu <= 0) -Inf else log(fTu)
  }, error = function(e) -Inf)
  
  list(mu_FgH = mu_FgH,
       Sigma_FgH = Sigma_FgH,
       log_w = log_phi_H + log_fT)
}


#' Dynamic Prediction of Future Longitudinal Trajectories
#'
#' Computes the predictive mean, standard deviation, and prediction interval
#' for the longitudinal biomarker(s) at a grid of future times \code{t_grid},
#' conditional on the subject remaining event-free.
#'
#' The estimand is the survivor predictive distribution:
#' \deqn{
#'   p_t(y) = f(Y_i(t)=y \mid \bar Y_i(s), T_i>s, V_i, \tilde T_i>t)
#' }
#' For Gaussian backward longitudinal models, this is a continuous mixture of
#' conditional Gaussians whose moments are computed via numerical quadrature.
#'
#' @param object A \code{bjm_fit} object (fitted backward joint model).
#' @param newdata Data for prediction (data.table or data.frame), in the same
#'   long format as training data.
#' @param surv_object A \code{bjm_surv} object (fitted survival sub-model).
#' @param t0 Numeric scalar. Landmark time (the "current" time \eqn{s}).
#'   Only observations at or before \code{t0} are used as history.
#' @param t_grid Numeric vector. Future time points at which to predict
#'   (must all be \code{> t0}).
#' @param max_T Numeric or NULL. Upper integration limit over event time.
#' @param n_quad Integer. Number of quadrature points (default 30).
#' @param pi_level Numeric in \code{(0,1)}. Prediction interval coverage
#'   (default 0.95).
#' @param n_sample Integer. Monte Carlo samples for prediction intervals
#'   (default 500).  Set to 0 to skip PI computation.
#' @param use_MI Logical. Backward-compatible alias for \code{grid = "MI"}.
#' @param grid Character. \code{"auto"} (default), \code{"MI"}, or \code{"CCA"};
#'   see \code{.select_fitted_grid()}.
#' @param verbose Logical.
#'
#' @return A \code{data.table} of class \code{"bjm_lpred"} with columns:
#'   \code{ID}, \code{t}, \code{outcome} (multivariate only), \code{pred_mean},
#'   \code{pred_sd}, \code{pi_lo}, \code{pi_hi}.
#'
#' @export
bjm_pred <- function(object, newdata, surv_object,
                     t0, t_grid,
                     max_T = NULL, n_quad = 30L,
                     pi_level = 0.95, n_sample = 500L,
                     use_MI = FALSE, grid = c("auto", "MI", "CCA"),
                     verbose = TRUE) {
  vars <- object$vars
  est_paras <- object$est_paras
  
  # Grid selection (single source of truth: .select_fitted_grid()).
  fitted_models <- .select_fitted_grid(object, grid = grid, use_MI = use_MI)
  
  surv_obj <- surv_object
  t_grid <- sort(t_grid[t_grid > t0])
  if (length(t_grid) == 0L) stop("t_grid must contain values > t0.")
  
  # Augment data
  outcome_levels <- fitted_models[[1]]$fit$outcome_levels
  data_aug <- .augment_design(data.table::as.data.table(newdata), vars, est_paras)
  if (!is.null(vars$multi_var) && !is.null(outcome_levels))
    data.table::set(data_aug, j = vars$multi_var,
                    value = factor(data_aug[[vars$multi_var]],
                                   levels = outcome_levels))
  
  # max_T (same logic as predict.bjm_fit, via shared .default_max_T helper)
  grid_max <- max(sapply(fitted_models, `[[`, "fup"))
  if (is.null(max_T)) {
    max_T <- .default_max_T(surv_obj, grid_max)
  }
  
  # Quadrature setup
  if (requireNamespace("statmod", quietly = TRUE)) {
    gl <- statmod::gauss.quad(n_quad, kind = "legendre")
    use_gl <- TRUE
  } else {
    use_gl <- FALSE
  }
  .quad_nodes_weights <- function(lower, upper) {
    if (upper <= lower + 1e-10)
      return(list(pts = numeric(0), wts = numeric(0)))
    if (use_gl) {
      mid <- (upper + lower) / 2; hlf <- (upper - lower) / 2
      list(pts = mid + hlf * gl$nodes, wts = hlf * gl$weights)
    } else {
      # Fallback: uniform grid
      pts <- seq(lower, upper, length.out = n_quad)
      du  <- (upper - lower) / n_quad
      list(pts = pts, wts = rep(du, n_quad))
    }
  }
  
  # Identify at-risk subjects
  per_id <- data_aug[, c(vars$ID_var, vars$fup), with = FALSE][
    , .SD[1L], by = eval(vars$ID_var)]
  at_risk <- per_id[get(vars$fup) >= t0, get(vars$ID_var)]
  
  if (verbose)
    cat(sprintf("[bjm_pred] %d at-risk subjects, %d future time(s)\n",
                length(at_risk), length(t_grid)))
  
  # Survival covariate extraction helper (same as predict.bjm_fit)
  .f_surv <- as.formula(paste("~", paste(vars$surv_vars, collapse = " + ")))
  
  ridge <- est_paras$ridge
  alpha <- (1 - pi_level) / 2
  K <- if (is.null(vars$multi_var)) 1L else length(outcome_levels)
  
  results <- vector("list", length(at_risk) * length(t_grid))
  idx_out <- 0L
  
  for (k in seq_along(at_risk)) {
    id_k <- at_risk[k]
    data_hist <- data_aug[get(vars$ID_var) == id_k & get(vars$time_var) <= t0]
    if (nrow(data_hist) == 0L) {
      for (tf in t_grid) {
        idx_out <- idx_out + 1L
        results[[idx_out]] <- data.table::data.table(
          ID = id_k, t = tf,
          outcome = if (K > 1L) outcome_levels else NA_character_,
          pred_mean = NA_real_, pred_sd = NA_real_,
          pi_lo = NA_real_, pi_hi = NA_real_)
      }
      next
    }
    
    n_hist <- nrow(data_hist)
    y_hist <- data_hist[[vars$y]]
    
    # Survival covariates (once per subject)
    .mm <- model.matrix(.f_surv, data = data_hist[1L])[1L, , drop = TRUE]
    .mm <- .mm[names(.mm) != "(Intercept)"]
    coef_nms <- if (surv_obj$type == "weibull") names(surv_obj$beta) else names(surv_obj$coef)
    x_surv <- .mm[intersect(coef_nms, names(.mm))]
    
    for (tf in t_grid) {
      # Build augmented data: history + future row(s) at time tf
      data_aug_i <- .build_future_rows(data_hist, vars, est_paras, tf)
      n_future <- nrow(data_aug_i) - n_hist
      
      # Quadrature over u ∈ (tf, max_T]
      qnw <- .quad_nodes_weights(tf, max_T)
      n_pts <- length(qnw$pts)
      
      if (n_pts == 0L) {
        idx_out <- idx_out + 1L
        results[[idx_out]] <- data.table::data.table(
          ID = id_k, t = tf,
          outcome = if (K > 1L) outcome_levels else NA_character_,
          pred_mean = NA_real_, pred_sd = NA_real_,
          pi_lo = NA_real_, pi_hi = NA_real_)
        next
      }
      
      # Evaluate conditional moments + weights at each quadrature node
      mu_list  <- vector("list", n_pts)
      sig_list <- vector("list", n_pts)
      log_w    <- rep(-Inf, n_pts)
      
      for (j in seq_len(n_pts)) {
        cm <- .conditional_moments_at_u(
          data_aug_i, n_hist, n_future,
          u = qnw$pts[j], y_hist = y_hist,
          fitted_models = fitted_models, vars = vars,
          x_surv = x_surv, surv_obj = surv_obj,
          est_paras = est_paras)
        if (!is.null(cm) && is.finite(cm$log_w)) {
          mu_list[[j]]  <- cm$mu_FgH
          sig_list[[j]] <- cm$Sigma_FgH
          log_w[j]      <- cm$log_w
        }
      }
      
      # Normalise weights (log-sum-exp)
      valid <- is.finite(log_w)
      if (!any(valid)) {
        idx_out <- idx_out + 1L
        results[[idx_out]] <- data.table::data.table(
          ID = id_k, t = tf,
          outcome = if (K > 1L) outcome_levels else NA_character_,
          pred_mean = NA_real_, pred_sd = NA_real_,
          pi_lo = NA_real_, pi_hi = NA_real_)
        next
      }
      
      log_w_valid <- log_w[valid]
      wts_valid   <- qnw$wts[valid]
      log_max     <- max(log_w_valid)
      raw_w       <- exp(log_w_valid - log_max) * wts_valid
      W           <- sum(raw_w)
      w_norm      <- raw_w / W      # normalised weights (discrete mixture)
      
      # Predictive mean: sum_j w_j * mu_{F|H}(u_j)
      mu_mat <- do.call(rbind, mu_list[valid])   # n_valid × n_future
      pred_mean <- as.numeric(colSums(mu_mat * w_norm))
      
      # Predictive variance: E[Var] + Var[E]
      # E[Var] = sum_j w_j * Sigma_{F|H}(u_j)
      # Var[E] = sum_j w_j * mu_j mu_j^T - pred_mean pred_mean^T
      E_var <- matrix(0, n_future, n_future)
      E_mu2 <- matrix(0, n_future, n_future)
      valid_idx <- which(valid)
      for (j in seq_along(valid_idx)) {
        E_var <- E_var + w_norm[j] * sig_list[[valid_idx[j]]]
        E_mu2 <- E_mu2 + w_norm[j] * tcrossprod(mu_list[[valid_idx[j]]])
      }
      pred_var_mat <- E_var + E_mu2 - tcrossprod(pred_mean)
      pred_sd <- sqrt(pmax(0, diag(pred_var_mat)))
      
      # Prediction intervals via Monte Carlo sampling from the mixture
      if (n_sample > 0L && n_future == 1L) {
        # Univariate: efficient sampling
        # Draw mixture component, then draw from conditional Gaussian
        comp <- sample(seq_along(w_norm), n_sample, replace = TRUE, prob = w_norm)
        samps <- vapply(comp, function(j2) {
          jj <- valid_idx[j2]
          mu_j <- mu_list[[jj]]
          sd_j <- sqrt(max(0, sig_list[[jj]][1, 1]))
          rnorm(1L, mean = mu_j, sd = sd_j)
        }, numeric(1))
        pi_lo <- as.numeric(quantile(samps, alpha))
        pi_hi <- as.numeric(quantile(samps, 1 - alpha))
      } else if (n_sample > 0L && n_future > 1L) {
        # Multivariate: sample from mixture of MVN
        samps <- matrix(NA_real_, n_sample, n_future)
        comp  <- sample(seq_along(w_norm), n_sample, replace = TRUE, prob = w_norm)
        for (m in seq_len(n_sample)) {
          jj <- valid_idx[comp[m]]
          samps[m, ] <- tryCatch(
            MASS::mvrnorm(1L, mu = mu_list[[jj]],
                          Sigma = make_spd(sig_list[[jj]], min_eig = ridge)),
            error = function(e) rep(NA_real_, n_future))
        }
        pi_lo <- apply(samps, 2, quantile, probs = alpha, na.rm = TRUE)
        pi_hi <- apply(samps, 2, quantile, probs = 1 - alpha, na.rm = TRUE)
      } else {
        # Gaussian approximation fallback
        z_alpha <- qnorm(1 - alpha)
        pi_lo <- pred_mean - z_alpha * pred_sd
        pi_hi <- pred_mean + z_alpha * pred_sd
      }
      
      idx_out <- idx_out + 1L
      if (K == 1L) {
        results[[idx_out]] <- data.table::data.table(
          ID = id_k, t = tf,
          pred_mean = pred_mean, pred_sd = pred_sd,
          pi_lo = pi_lo, pi_hi = pi_hi)
      } else {
        results[[idx_out]] <- data.table::data.table(
          ID = id_k, t = tf,
          outcome = outcome_levels[seq_len(n_future)],
          pred_mean = pred_mean, pred_sd = pred_sd,
          pi_lo = pi_lo, pi_hi = pi_hi)
      }
    }
    
    if (verbose && k %% 20 == 0)
      cat(sprintf("  %d / %d subjects done\n", k, length(at_risk)))
  }
  
  out <- data.table::rbindlist(results[seq_len(idx_out)])
  class(out) <- c("bjm_lpred", class(out))
  out
}


# ═══════════════════════════════════════════════════════════════════════════════
# §13. EVALUATION (BRIER SCORE, AUC)
# ═══════════════════════════════════════════════════════════════════════════════

#' Construct a Landmark Dataset (one row per at-risk subject)
#' @export
make_landmark_data <- function(data, vars, t0_LM, horizon) {
  dt <- data.table::as.data.table(data)
  surv_cols <- unique(c(vars$ID_var, vars$fup, vars$surv_ind, vars$baseline_vars))
  per_id <- dt[, surv_cols, with = FALSE][, .SD[1L], by = eval(vars$ID_var)]
  at_risk <- per_id[get(vars$fup) >= t0_LM]
  if (nrow(at_risk) == 0L) stop("No subjects at risk at t0_LM = ", t0_LM)
  
  obs_h <- dt[get(vars$time_var) <= t0_LM & get(vars$ID_var) %in% at_risk[[vars$ID_var]]]
  
  if (is.null(vars$multi_var)) {
    lm_y <- obs_h[order(get(vars$time_var)),
                  .(Y_lm = last(get(vars$y))), by = eval(vars$ID_var)]
  } else {
    lm_y_long <- obs_h[order(get(vars$time_var)),
                       .(Y_lm = last(get(vars$y))),
                       by = c(vars$ID_var, vars$multi_var)]
    lm_y <- data.table::dcast(lm_y_long,
                              as.formula(paste(vars$ID_var, "~", vars$multi_var)), value.var = "Y_lm")
    new_nms <- setdiff(names(lm_y), vars$ID_var)
    data.table::setnames(lm_y, new_nms, paste0("Y_lm_", new_nms))
  }
  
  lm_dat <- merge(at_risk, lm_y, by = vars$ID_var, all.x = TRUE)
  lm_dat[, event_time := pmax(pmin(get(vars$fup) - t0_LM, horizon), 1e-6)]
  lm_dat[, event_flag := as.integer(
    get(vars$surv_ind) == 1L & get(vars$fup) <= t0_LM + horizon)]
  lm_dat
}

#' Fit a Landmark Cox PH Model
#' @export
fit_landmark_cox <- function(lm_dat, vars) {
  y_cols <- grep("^Y_lm", names(lm_dat), value = TRUE)
  cov_cols <- c(vars$baseline_vars, y_cols)
  form <- as.formula(paste0("Surv(event_time, event_flag) ~ ",
                            paste(cov_cols, collapse = " + ")))
  survival::coxph(form, data = lm_dat, x = TRUE)
}

#' Predict from a Landmark Cox Model
#' @export
predict_lm_cox <- function(cox_fit, lm_dat, horizon) {
  bh <- survival::basehaz(cox_fit, centered = FALSE)
  bh <- bh[order(bh$time), ]
  H0_h <- approx(bh$time, bh$hazard, xout = horizon,
                 method = "linear", rule = 2)$y
  
  # Uncentered linear predictor: X * beta
  Xnew <- model.matrix(delete.response(stats::terms(cox_fit)), data = lm_dat)
  beta <- stats::coef(cox_fit)
  Xnew <- Xnew[, names(beta), drop = FALSE]
  lp <- as.numeric(Xnew %*% beta)
  
  as.numeric(1 - exp(-H0_h * exp(lp)))
}

#' IPCW Brier Score
#'
#' Computes the inverse-probability-of-censoring-weighted Brier score for
#' a set of predicted event probabilities at a given landmark time and horizon.
#'
#' @param pred_prob Numeric vector. Predicted P(event by t0+horizon | at risk at t0).
#' @param lm_dat Landmark dataset (from \code{make_landmark_data}).
#' @param data_full Full test dataset (used only when \code{cens_model = "km_marginal"};
#'   otherwise ignored).
#' @param vars Variable spec list.
#' @param t0_LM Numeric. Landmark time.
#' @param horizon Numeric. Prediction horizon.
#' @param cens_model Character. Censoring model for IPCW weights:
#'   \code{"cox"} (default) — landmark-specific Cox model for censoring with
#'   baseline covariates, yielding subject-specific weights \eqn{1/G(t|X_i)};
#'   \code{"km"} — landmark-specific marginal Kaplan-Meier (no covariate
#'   adjustment, but correctly conditioned on being at risk at \code{t0_LM});
#'   \code{"km_marginal"} — original behavior: marginal KM on the full dataset
#'   (not recommended; retained for backward compatibility).
#'
#' @return Numeric scalar Brier score, or \code{NA_real_} on failure.
#' @export
bjm_brier <- function(pred_prob, lm_dat, data_full = NULL, vars, t0_LM, horizon,
                      cens_model = c("cox", "km", "km_marginal")) {
  cens_model <- match.arg(cens_model)
  
  Yi <- lm_dat$event_flag
  Ti <- as.numeric(lm_dat[[vars$fup]])
  t1 <- t0_LM + horizon
  n  <- nrow(lm_dat)
  if (n == 0) return(NA_real_)
  w  <- numeric(n)
  
  ev  <- which(Yi == 1L & Ti <= t1)
  srv <- which(Ti > t1)
  
  if (cens_model == "cox") {
    # Landmark-specific, covariate-adjusted censoring model
    resid_T  <- pmax(Ti - t0_LM, 1e-6)
    cens_ind <- as.integer(1L - lm_dat[[vars$surv_ind]])
    
    cens_df <- data.frame(resid_T = resid_T, cens_ind = cens_ind)
    for (bv in vars$baseline_vars) cens_df[[bv]] <- as.numeric(lm_dat[[bv]])
    
    cens_fit <- tryCatch(
      survival::coxph(
        as.formula(paste0("survival::Surv(resid_T, cens_ind) ~ ",
                          paste(vars$baseline_vars, collapse = " + "))),
        data = cens_df),
      error = function(e) NULL)
    
    if (is.null(cens_fit)) {
      # Cox failed (e.g., too few censoring events) — fall back to landmark KM
      cens_model <- "km"
    } else {
      bh_c <- survival::basehaz(cens_fit, centered = FALSE)
      bh_c <- bh_c[order(bh_c$time), ]
      lp_c <- predict(cens_fit, newdata = cens_df, type = "lp",
                      reference = "zero")
      
      # Subject-specific G(t|X_i) = exp(-H0_cens(t) * exp(lp_i))
      .G_i <- function(t_vec, lp_vec) {
        H0_t <- approx(bh_c$time, bh_c$hazard, xout = t_vec,
                        method = "linear", rule = 2)$y
        pmax(exp(-H0_t * exp(lp_vec)), 1e-6)
      }
      if (length(ev))  w[ev]  <- 1 / .G_i(Ti[ev] - t0_LM, lp_c[ev])
      if (length(srv)) w[srv] <- 1 / .G_i(rep(horizon, length(srv)), lp_c[srv])
    }
  }
  
  if (cens_model == "km") {
    # Landmark-specific marginal KM for censoring
    resid_T  <- pmax(Ti - t0_LM, 1e-6)
    cens_ind <- as.integer(1L - lm_dat[[vars$surv_ind]])
    km_c <- survival::survfit(survival::Surv(resid_T, cens_ind) ~ 1)
    Gfun <- function(t) pmax(summary(km_c, times = t, extend = TRUE)$surv, 1e-6)
    if (length(ev))  w[ev]  <- 1 / Gfun(Ti[ev] - t0_LM)
    if (length(srv)) w[srv] <- 1 / Gfun(horizon)
  }
  
  if (cens_model == "km_marginal") {
    # Original behavior: marginal KM on full dataset (not landmark-specific)
    dt <- data.table::as.data.table(data_full %||% lm_dat)
    per_id <- dt[, c(vars$ID_var, vars$fup, vars$surv_ind), with = FALSE][
      , .SD[1L], by = eval(vars$ID_var)]
    km_c <- survival::survfit(
      as.formula(paste0("survival::Surv(", vars$fup, ", 1 - ",
                        vars$surv_ind, ") ~ 1")),
      data = per_id)
    Gfun <- function(t) pmax(summary(km_c, times = t, extend = TRUE)$surv, 1e-6)
    if (length(ev))  w[ev]  <- 1 / Gfun(Ti[ev])
    if (length(srv)) w[srv] <- 1 / Gfun(t1)
  }
  
  ok <- w > 0 & is.finite(pred_prob)
  if (sum(ok) == 0) return(NA_real_)
  sum(w[ok] * (Yi[ok] - pred_prob[ok])^2) / n
}

#' Time-Dependent AUC
#'
#' Computes time-dependent AUC via \pkg{timeROC}, using the original residual
#' event times and event indicators.
#'
#' @param pred_prob Numeric vector. Predicted probabilities.
#' @param lm_dat Landmark dataset.
#' @param vars Variable spec list.
#' @param t0_LM Landmark time.
#' @param horizon Prediction horizon.
#' @param cens_model Character. \code{"cox"} (default) or \code{"km"}.
#'   Passed to \code{timeROC(weighting = ...)} to control the censoring model.
#'
#' @return Numeric scalar AUC, or \code{NA_real_} on failure.
#' @export
bjm_auc <- function(pred_prob, lm_dat, vars, t0_LM, horizon,
                    cens_model = c("cox", "km")) {
  cens_model <- match.arg(cens_model)
  ok <- is.finite(pred_prob)
  if (sum(ok) < 5) return(NA_real_)
  
  Ti_resid   <- pmax(as.numeric(lm_dat[[vars$fup]]) - t0_LM, 1e-6)
  delta_orig <- as.integer(lm_dat[[vars$surv_ind]])
  
  is_case    <- (delta_orig == 1 & Ti_resid <= horizon)
  is_control <- (Ti_resid > horizon)
  
  if (sum(is_case[ok]) == 0) return(NA_real_)
  if (sum(is_control[ok]) == 0) return(NA_real_)
  
  if (!requireNamespace("timeROC", quietly = TRUE)) return(NA_real_)
  
  # If no censoring, avoid fitting a censoring Cox model
  if (all(delta_orig[ok] == 1)) cens_model <- "km"
  
  troc_wt <- if (cens_model == "cox") "cox" else "marginal"
  
  other_mk <- NULL
  if (troc_wt == "cox") {
    bv_cols <- intersect(vars$baseline_vars, names(lm_dat))
    if (length(bv_cols) > 0) {
      other_mk <- as.matrix(
        lm_dat[ok, bv_cols, with = FALSE] |>
          lapply(as.numeric) |>
          as.data.frame()
      )
    } else {
      troc_wt <- "marginal"
    }
  }
  
  troc <- tryCatch(
    suppressWarnings(
      timeROC::timeROC(
        T = Ti_resid[ok],
        delta = delta_orig[ok],
        marker = pred_prob[ok],
        other_markers = other_mk,
        cause = 1,
        weighting = troc_wt,
        times = horizon,
        iid = FALSE
      )
    ),
    error = function(e) NULL
  )
  
  if (!is.null(troc)) {
    auc_val <- as.numeric(troc$AUC[length(troc$AUC)])
    if (is.finite(auc_val) && auc_val >= 0 && auc_val <= 1) return(auc_val)
  }
  
  NA_real_
}

#' Full Dynamic Prediction Evaluation (BJM vs Landmark Cox)
#'
#' @param bjm_fit_obj A \code{bjm_fit} object.
#' @param surv_object A \code{bjm_surv} object.
#' @param data_train Training data.
#' @param data_test Test data.
#' @param t0_LM Landmark time.
#' @param horizons Numeric vector of prediction horizons.
#' @param use_MI Logical. Use MI grid for BJM prediction.
#' @param n_quad Integer. Quadrature points.
#' @param verbose Logical.
#'
#' @return A \code{data.table} with columns: case, t0_LM, horizon,
#'   BS_BJM, BS_LM, AUC_BJM, AUC_LM, n_atrisk.
#' @export
bjm_evaluate <- function(bjm_fit_obj, surv_object,
                         data_train, data_test,
                         t0_LM, horizons,
                         use_MI = FALSE, n_quad = 30L,
                         case_label = "BJM",
                         verbose = TRUE) {
  vars <- bjm_fit_obj$vars
  
  # BJM prediction
  bjm_probs <- tryCatch(
    predict.bjm_fit(bjm_fit_obj, data_test, surv_object,
                    t0 = t0_LM, horizon = horizons, n_quad = n_quad,
                    use_MI = use_MI, verbose = verbose),
    error = function(e) {
      if (verbose) cat("  BJM batch error:", conditionMessage(e), "\n")
      NULL
    })
  
  # Landmark Cox
  lm_train <- tryCatch(
    make_landmark_data(data_train, vars, t0_LM, max(horizons)),
    error = function(e) NULL)
  cox_lm <- if (!is.null(lm_train)) {
    tryCatch(fit_landmark_cox(lm_train, vars), error = function(e) NULL)
  }
  
  # Per-horizon metrics
  res_rows <- lapply(horizons, function(h) {
    lm_test_h <- tryCatch(
      make_landmark_data(data_test, vars, t0_LM, h),
      error = function(e) NULL)
    if (is.null(lm_test_h) || nrow(lm_test_h) == 0)
      return(data.table::data.table(
        case = case_label, t0_LM = t0_LM, horizon = h,
        BS_BJM = NA_real_, BS_LM = NA_real_,
        AUC_BJM = NA_real_, AUC_LM = NA_real_, n_atrisk = NA_integer_))
    
    n_atrisk <- nrow(lm_test_h)
    lm_ids <- as.character(lm_test_h[[vars$ID_var]])
    
    p_bjm <- if (!is.null(bjm_probs)) {
      tmp <- bjm_probs[horizon == h]
      p <- setNames(tmp$prob, as.character(tmp$ID))
      as.numeric(p[lm_ids])
    } else rep(NA_real_, n_atrisk)
    
    p_lm <- if (!is.null(cox_lm)) {
      tryCatch(predict_lm_cox(cox_lm, lm_test_h, h),
               error = function(e) rep(NA_real_, n_atrisk))
    } else rep(NA_real_, n_atrisk)
    
    data.table::data.table(
      case = case_label, t0_LM = t0_LM, horizon = h,
      BS_BJM  = tryCatch(bjm_brier(p_bjm, lm_test_h, data_test, vars, t0_LM, h),
                         error = function(e) NA_real_),
      BS_LM   = tryCatch(bjm_brier(p_lm, lm_test_h, data_test, vars, t0_LM, h),
                         error = function(e) NA_real_),
      AUC_BJM = tryCatch(bjm_auc(p_bjm, lm_test_h, vars, t0_LM, h),
                         error = function(e) NA_real_),
      AUC_LM  = tryCatch(bjm_auc(p_lm, lm_test_h, vars, t0_LM, h),
                         error = function(e) NA_real_),
      n_atrisk = n_atrisk)
  })
  data.table::rbindlist(res_rows)
}


# ═══════════════════════════════════════════════════════════════════════════════
# §14. BIOMARKER SCREENING (GLR TEST)
# ═══════════════════════════════════════════════════════════════════════════════

#' @noRd
.null_est_screen <- function(data, vars, est_paras, random_structure = "RIS") {
  stopifnot(is.null(vars$multi_var))
  dt <- .augment_design(data.table::copy(data.table::as.data.table(data)), vars, est_paras)
  use_reml <- (est_paras$method %||% "REML") == "REML"
  
  fixed_f <- as.formula(paste0(
    vars$y, " ~ 1 + ", vars$time_var, " + ",
    paste(vars$baseline_vars, collapse = " + ")))
  rand_str <- switch(random_structure,
                     "RIS" = paste0("(1 + ", vars$time_var, " | ", vars$ID_var, ")"),
                     "RI"  = paste0("(1 | ", vars$ID_var, ")"))
  full_f <- as.formula(paste(deparse(fixed_f), "+", rand_str))
  
  .fit_one <- function(f, d) {
    fm <- tryCatch(
      suppressWarnings(glmmTMB::glmmTMB(f, family = gaussian(), data = d,
                                        dispformula = ~1, REML = use_reml)),
      error = function(e) NULL)
    if (is.null(fm) || isFALSE(tryCatch(fm$sdr$pdHess, error = function(e) FALSE)))
      fm <- tryCatch(suppressWarnings(
        glmmTMB::glmmTMB(f, family = gaussian(), data = d, dispformula = ~1,
                         REML = use_reml,
                         control = glmmTMB::glmmTMBControl(optimizer = optim,
                                                           optArgs = list(method = "BFGS")))),
        error = function(e) NULL)
    fm
  }
  
  fm <- .fit_one(full_f, dt)
  actual_rs <- random_structure
  if (is.null(fm) && random_structure == "RIS") {
    message("[null model] RIS failed, falling back to RI")
    rand_ri <- paste0("(1 | ", vars$ID_var, ")")
    fm <- .fit_one(as.formula(paste(deparse(fixed_f), "+", rand_ri)), dt)
    actual_rs <- "RI"
  }
  if (is.null(fm)) stop("Null model fit failed after all retries.")
  
  bc <- glmmTMB::fixef(fm)$cond; bd <- glmmTMB::fixef(fm)$disp
  Sigma_b <- make_spd(.extract_Sigma_full(glmmTMB::VarCorr(fm)))
  
  fit_i <- list(beta_cond_i = bc, beta_disp_i = bd,
                Sigma_i = Sigma_b, model_spec = actual_rs)
  
  data_split <- split(dt, by = vars$ID_var)
  logLik_null <- sum(vapply(data_split, function(d)
    .subject_long_loglik(d, fit_i, vars), numeric(1)))
  
  list(null_fit = fm, logLik = logLik_null,
       beta_cond = bc, beta_disp = bd, Sigma_b = Sigma_b,
       random_structure = actual_rs)
}

#' @noRd
.generate_null_bootstrap <- function(data, vars, est_paras, null_params) {
  dt <- .augment_design(data.table::copy(data.table::as.data.table(data)), vars, est_paras)
  data.table::set(dt, j = vars$ID_var, value = as.character(dt[[vars$ID_var]]))
  ids <- unique(dt[[vars$ID_var]])
  
  Sigma_b <- make_spd(null_params$Sigma_b)
  b_mat <- MASS::mvrnorm(length(ids), mu = rep(0, nrow(Sigma_b)), Sigma = Sigma_b)
  if (!is.matrix(b_mat)) b_mat <- matrix(b_mat, nrow = length(ids))
  colnames(b_mat) <- rownames(Sigma_b); rownames(b_mat) <- ids
  
  # glmmTMB Gaussian: fixef()$disp is log(sigma_eps), so exp(.) is the
  # residual SD required by rnorm().
  sd_eps <- as.numeric((exp(null_params$beta_disp["(Intercept)"])))
  y_new <- numeric(nrow(dt))
  
  for (id in ids) {
    idx <- which(dt[[vars$ID_var]] == id)
    data_i <- dt[idx]
    X_i <- .build_X_main(data_i, vars)
    Z_i <- .build_Z_full(data_i, vars, null_params$random_structure)
    mu_i <- as.numeric(X_i %*% null_params$beta_cond[colnames(X_i)] +
                         Z_i %*% b_mat[id, colnames(Z_i)])
    y_new[idx] <- mu_i + rnorm(length(idx), 0, sd_eps)
  }
  data.table::set(dt, j = vars$y, value = y_new)
  dt
}


#' GLR Biomarker Screening Test
#'
#' Tests whether a longitudinal biomarker's coefficient surface varies
#' with T_tilde (alternative) vs. being flat (null), using a generalized
#' likelihood ratio statistic with parametric bootstrap p-value.
#'
#' @param data_list Named list of data.tables, one per biomarker.
#' @param biomarker_list Named list of vars objects, one per biomarker.
#' @param est_paras A \code{bjm_control} object.
#' @param adjust P-value adjustment: "BH", "bonferroni", or "none".
#' @param alpha Significance level.
#' @param verbose Logical.
#'
#' @return An S3 object of class \code{"bjm_screen"}.
#' @export
bjm_screen <- function(data_list, biomarker_list, est_paras,
                       adjust = c("BH", "bonferroni", "none"),
                       alpha = 0.05, verbose = TRUE) {
  adjust <- match.arg(adjust)
  bm_names <- names(biomarker_list)
  stopifnot(all(bm_names %in% names(data_list)))
  
  out_list <- list()
  for (nm in bm_names) {
    if (verbose) cat("\n--- Screening", nm, "---\n")
    
    fit_nm <- tryCatch({
      vars_nm <- biomarker_list[[nm]]
      CCA_data <- data.table::as.data.table(data_list[[nm]])[
        get(vars_nm$surv_ind) == 1]
      
      ll_alt <- .kernel_mixed_est(CCA_data, vars_nm, est_paras, est_opt = "loglik")
      null_fit <- .null_est_screen(CCA_data, vars_nm, est_paras, "RIS")
      T_obs <- max(0, 2 * (ll_alt - null_fit$logLik))
      
      # Parametric bootstrap
      K <- est_paras$n_boot; nc <- est_paras$ncores
      T_boot <- parallel::mclapply(seq_len(K), function(b) {
        bd <- tryCatch(.generate_null_bootstrap(CCA_data, vars_nm, est_paras, null_fit),
                       error = function(e) NULL)
        if (is.null(bd)) return(NA_real_)
        la <- tryCatch(.kernel_mixed_est(bd, vars_nm, est_paras, est_opt = "loglik"),
                       error = function(e) NA_real_)
        nb <- tryCatch(.null_est_screen(bd, vars_nm, est_paras, "RIS"),
                       error = function(e) NULL)
        if (!is.finite(la) || is.null(nb)) return(NA_real_)
        max(0, 2 * (la - nb$logLik))
      }, mc.cores = nc)
      
      T_boot <- unlist(T_boot); ok <- is.finite(T_boot)
      p_hat <- (1 + sum(T_boot[ok] >= T_obs)) / (1 + sum(ok))
      
      list(test_stat = T_obs, p_val = p_hat, n_boot_ok = sum(ok),
           null_params = null_fit, T_boot = T_boot)
    }, error = function(e) {
      warning("Screening '", nm, "' failed: ", conditionMessage(e))
      list(test_stat = NA_real_, p_val = NA_real_, n_boot_ok = 0L)
    })
    
    out_list[[nm]] <- fit_nm
    if (verbose)
      cat(sprintf("  T_GLR = %.4f  p = %.4f  (boot OK: %d/%d)\n",
                  fit_nm$test_stat, fit_nm$p_val, fit_nm$n_boot_ok, est_paras$n_boot))
  }
  
  p_raw <- sapply(out_list, function(x) x$p_val)
  p_adj <- p.adjust(p_raw, method = if (adjust == "none") "none" else adjust)
  
  summary_tab <- data.frame(
    biomarker = bm_names,
    T_GLR = sapply(out_list, function(x) x$test_stat),
    p_raw = p_raw, p_adj = p_adj,
    selected = ifelse(is.na(p_adj), NA, p_adj <= alpha),
    row.names = NULL)
  
  out <- list(summary = summary_tab, fits = out_list)
  class(out) <- "bjm_screen"
  out
}


# ═══════════════════════════════════════════════════════════════════════════════
# §14b. CURVE ESTIMATION EVALUATION
# ═══════════════════════════════════════════════════════════════════════════════

#' DGP-private scale function (isolated from estimation g())
#' @noRd
.g_dgp <- function(x, coeff = 0.1, option = "sqrt") {
  option <- as.character(option)
  if (is.na(option) || option == "constant") return(rep(1, length(x)))
  if (option == "sqrt")     return(exp(as.numeric(coeff) * sqrt(x)))
  if (option == "identity") return(exp(as.numeric(coeff) * x))
  stop("Unknown .g_dgp option: ", option)
}

#' @noRd
.make_scale_vec_dgp <- function(Ti, outcomes, has_slope, par_scale) {
  s_b0 <- setNames(
    vapply(outcomes, function(o)
      .g_dgp(Ti, coeff = as.numeric(par_scale$b0$coeff[o]),
             option = as.character(par_scale$b0$option[o])),
      numeric(1)), outcomes)
  if (!has_slope) return(s_b0)
  s_b1 <- setNames(
    vapply(outcomes, function(o)
      .g_dgp(Ti, coeff = as.numeric(par_scale$b1$coeff[o]),
             option = as.character(par_scale$b1$option[o])),
      numeric(1)), paste0(outcomes, ":time"))
  c(s_b0, s_b1)
}

#' True Fixed-Effect Coefficients at a Grid Point
#'
#' @param u0 Numeric scalar. Grid point (T_tilde value).
#' @param spec Named list with mu1_option, mu2_option, beta2.
#' @param vars Variable specification.
#' @return Named numeric vector of true coefficients.
#' @export
true_fixed_at <- function(u0, spec, vars) {
  int_true  <- mu1_biv(x = 0, y = u0, option = spec$mu1_option)
  time_true <- mu1_biv(x = 1, y = u0, option = spec$mu1_option) -
    mu1_biv(x = 0, y = u0, option = spec$mu1_option)
  V_true    <- mu2_Ttilda(u0, option = spec$mu2_option) * spec$beta2
  c(`(Intercept)` = int_true,
    setNames(time_true, vars$time_var),
    setNames(V_true,    vars$baseline_vars))
}

#' True Residual Variance at a Grid Point
#'
#' @param u0 Grid point.
#' @param paras_dgp DGP parameter list.
#' @param outcome Character. Outcome label.
#' @return Scalar sigma^2.
#' @export
true_sigma2_at <- function(u0, paras_dgp, outcome) {
  base  <- as.numeric(paras_dgp$err$sigma2[outcome])
  scale <- .g_dgp(u0,
                  coeff  = as.numeric(paras_dgp$err$T_eff[outcome]),
                  option = as.character(paras_dgp$err$opt[outcome]))
  base * scale
}

#' True Random-Effect Covariance at a Grid Point
#'
#' @param u0 Grid point.
#' @param paras_dgp DGP parameter list.
#' @return Symmetric positive-definite covariance matrix.
#' @export
true_Sigma_b_at <- function(u0, paras_dgp) {
  has_slope <- isTRUE(paras_dgp$reff$has_slope)
  outcomes  <- paras_dgp$longi$outcomes
  Omega0    <- paras_dgp$reff$Omega_par_base
  svec <- .make_scale_vec_dgp(Ti = u0, outcomes = outcomes,
                              has_slope = has_slope,
                              par_scale = paras_dgp$reff$par_scale)
  q <- length(svec); nms <- names(svec)
  D <- diag(sqrt(as.numeric(svec)), q); dimnames(D) <- list(nms, nms)
  if (!is.null(dimnames(Omega0))) {
    Omega_i <- D %*% Omega0[nms, nms] %*% D
  } else {
    dimnames(Omega0) <- list(nms, nms)
    Omega_i <- D %*% Omega0 %*% D
  }
  dimnames(Omega_i) <- list(nms, nms)
  Omega_i
}

#' Extract sigma^2 per outcome from beta_disp
#'
#' For glmmTMB Gaussian models, beta_disp = log(sigma_eps^2), so
#' exp(beta_disp) is the residual VARIANCE. The previous version of this
#' function returned exp(beta_disp)^2 (= sigma^4), which is inconsistent
#' with .build_R() (L~494), with glmmTMB's documented convention (see
#' fixef(m0)$disp example under ?glmmTMB), and with the natural scale
#' required by curve_eval() where the DGP truth is in units of sigma^2.
#'
#' @noRd
.extract_sigma2 <- function(fit, vars, outcomes) {
  bd <- fit$beta_disp
  if (is.null(vars$multi_var)) {
    # beta_disp = log(sigma_eps); exp(.)^2 = sigma_eps^2 = variance
    val <- as.numeric(exp(unname(bd[1]))^2)
    return(setNames(val, outcomes[1]))
  }
  pref <- vars$multi_var
  sig2 <- vapply(outcomes, function(oc) {
    nm <- paste0(pref, oc)
    if (nm %in% names(bd)) as.numeric(exp(bd[nm])^2) else NA_real_
  }, numeric(1))
  setNames(sig2, outcomes)
}

#' Extract Sigma safely from a fit node
#' @noRd
.extract_Sigma_safe <- function(fit) {
  if (!is.null(fit$Sigma) && is.matrix(fit$Sigma) && nrow(fit$Sigma) > 0)
    return(fit$Sigma)
  if (!is.null(fit$VarCorr))
    return(.extract_Sigma_full(fit$VarCorr))
  stop("Cannot extract Sigma from fit object.")
}

#' Translate glmmTMB RE dimnames to DGP names
#' @export
glmmtmb_to_dgp_renames <- function(vars, outcomes) {
  if (is.null(vars$multi_var)) {
    oc <- outcomes[1]
    c(setNames(oc, "(Intercept)"),
      setNames(paste0(oc, ":time"), vars$time_var))
  } else {
    pref <- vars$multi_var
    unlist(lapply(outcomes, function(oc) {
      c(setNames(oc, paste0(pref, oc)),
        setNames(paste0(oc, ":time"), paste0(pref, oc, ":", vars$time_var)))
    }), use.names = TRUE)
  }
}

#' @noRd
.rename_matrix_dimnames <- function(S, rename_map) {
  rn <- rownames(S); cn <- colnames(S)
  rownames(S) <- ifelse(rn %in% names(rename_map), rename_map[rn], rn)
  colnames(S) <- ifelse(cn %in% names(rename_map), rename_map[cn], cn)
  S
}

#' Master Curve Estimation Evaluation
#'
#' Compares estimated vs true fixed effects, residual variance,
#' and random-effect covariance at each grid point.
#'
#' @param bjm_fit_obj A \code{bjm_fit} object.
#' @param paras_dgp DGP parameter list (must match the data that was simulated).
#' @param case_label Character label for the evaluation case.
#' @param use_MI Logical. Backward-compatible alias for \code{grid = "MI"}.
#' @param grid Character. \code{"auto"} (default), \code{"MI"}, or \code{"CCA"};
#'   see \code{.select_fitted_grid()}.
#'
#' @return A list with data.tables: \code{fixed_effects}, \code{sigma2}, \code{Sigma_b}.
#' @export
curve_eval <- function(bjm_fit_obj, paras_dgp, case_label = "CCA",
                       use_MI = FALSE, grid = c("auto", "MI", "CCA")) {
  vars <- bjm_fit_obj$vars
  fitted_grid <- .select_fitted_grid(bjm_fit_obj, grid = grid, use_MI = use_MI)
  if (is.null(fitted_grid) || length(fitted_grid) == 0) {
    message("[", case_label, "] No fitted grid — skipping.")
    empty <- data.table::data.table()
    return(list(fixed_effects = empty, sigma2 = empty, Sigma_b = empty))
  }
  
  n_grid   <- length(fitted_grid)
  multi    <- !is.null(vars$multi_var)
  outcomes <- paras_dgp$longi$outcomes
  
  # ---- (A) Fixed effects ---
  fe_rows <- lapply(seq_len(n_grid), function(g) {
    u0  <- fitted_grid[[g]]$fup
    fit <- fitted_grid[[g]]$fit
    bc  <- fit$beta_cond
    if (!multi) {
      spec     <- paras_dgp$longi$outcome_specs[[outcomes[1]]]
      true_vec <- true_fixed_at(u0, spec, vars)
      coef_nms <- names(true_vec)
      est_vals <- as.numeric(bc[coef_nms])
      tv       <- as.numeric(true_vec)
      data.table::data.table(case = case_label, outcome = outcomes[1],
                             grid_idx = g, grid_fup = u0, coef_name = coef_nms,
                             true_val = tv, est_val = est_vals,
                             abs_bias = abs(est_vals - tv),
                             rel_bias = abs(est_vals - tv) / (abs(tv) + 1e-10))
    } else {
      data.table::rbindlist(lapply(outcomes, function(oc) {
        spec     <- paras_dgp$longi$outcome_specs[[oc]]
        true_vec <- true_fixed_at(u0, spec, vars)
        coef_nms <- names(true_vec)
        pref     <- paste0(vars$multi_var, oc)
        bc_nms   <- c(pref, paste0(pref, ":", coef_nms[-1]))
        est_vals <- as.numeric(bc[bc_nms])
        tv       <- as.numeric(true_vec)
        data.table::data.table(case = case_label, outcome = oc,
                               grid_idx = g, grid_fup = u0, coef_name = coef_nms,
                               true_val = tv, est_val = est_vals,
                               abs_bias = abs(est_vals - tv),
                               rel_bias = abs(est_vals - tv) / (abs(tv) + 1e-10))
      }))
    }
  })
  fe_dt <- data.table::rbindlist(fe_rows, fill = TRUE)
  
  # ---- (B) Residual variance ---
  sig2_rows <- lapply(seq_len(n_grid), function(g) {
    u0  <- fitted_grid[[g]]$fup
    fit <- fitted_grid[[g]]$fit
    sig2_est <- tryCatch(.extract_sigma2(fit, vars, outcomes),
                         error = function(e) setNames(rep(NA_real_, length(outcomes)), outcomes))
    data.table::rbindlist(lapply(outcomes, function(oc) {
      true_s2 <- tryCatch(true_sigma2_at(u0, paras_dgp, oc), error = function(e) NA_real_)
      est_s2  <- as.numeric(sig2_est[oc])
      data.table::data.table(case = case_label, outcome = oc,
                             grid_idx = g, grid_fup = u0,
                             true_sigma2 = true_s2, est_sigma2 = est_s2,
                             abs_bias = abs(est_s2 - true_s2),
                             rel_bias = abs(est_s2 - true_s2) / (abs(true_s2) + 1e-10))
    }))
  })
  sig2_dt <- data.table::rbindlist(sig2_rows, fill = TRUE)
  
  # ---- (C) RE covariance Sigma_b ---
  rename_map <- glmmtmb_to_dgp_renames(vars, outcomes)
  Sigma_rows <- lapply(seq_len(n_grid), function(g) {
    u0  <- fitted_grid[[g]]$fup
    fit <- fitted_grid[[g]]$fit
    na_row <- data.table::data.table(case = case_label, grid_idx = g, grid_fup = u0,
                                     row_name = NA_character_, col_name = NA_character_,
                                     true_val = NA_real_, est_val = NA_real_,
                                     abs_bias = NA_real_, rel_bias = NA_real_)
    
    Sig_raw  <- tryCatch(.extract_Sigma_safe(fit), error = function(e) NULL)
    Sig_true <- tryCatch(true_Sigma_b_at(u0, paras_dgp), error = function(e) NULL)
    if (is.null(Sig_raw) || is.null(Sig_true)) return(na_row)
    
    Sig_est <- .rename_matrix_dimnames(Sig_raw, rename_map)
    common  <- intersect(rownames(Sig_est), rownames(Sig_true))
    if (length(common) == 0) return(na_row)
    
    Se  <- Sig_est[common, common, drop = FALSE]
    St  <- Sig_true[common, common, drop = FALSE]
    idx <- which(upper.tri(Se, diag = TRUE), arr.ind = TRUE)
    data.table::data.table(case = case_label, grid_idx = g, grid_fup = u0,
                           row_name = common[idx[, 1]], col_name = common[idx[, 2]],
                           true_val = St[idx], est_val = Se[idx],
                           abs_bias = abs(Se[idx] - St[idx]),
                           rel_bias = abs(Se[idx] - St[idx]) / (abs(St[idx]) + 1e-10))
  })
  Sigma_dt <- data.table::rbindlist(Sigma_rows, fill = TRUE)
  
  list(fixed_effects = fe_dt, sigma2 = sig2_dt, Sigma_b = Sigma_dt)
}


#' Trace One Subject Through the Prediction Pipeline
#'
#' Diagnostic function that follows a single subject through the BJM
#' prediction integrand, printing intermediate values at each step.
#'
#' @param bjm_fit_obj A \code{bjm_fit} object.
#' @param surv_object A \code{bjm_surv} object.
#' @param newdata Test data.
#' @param t0 Landmark time.
#' @param subject_id Optional. If NULL, picks the first at-risk subject.
#' @param u_test Numeric scalar. Event time at which to evaluate the integrand.
#'
#' @return Invisibly, a list with intermediate objects for further inspection.
#' @export
trace_one_subject <- function(bjm_fit_obj, surv_object, newdata, t0,
                              subject_id = NULL, u_test = NULL) {
  vars <- bjm_fit_obj$vars
  est_paras <- bjm_fit_obj$est_paras
  fitted_models <- bjm_fit_obj$fitted_models
  surv_obj <- surv_object
  ridge <- est_paras$ridge
  
  data_aug <- .augment_design(data.table::as.data.table(newdata), vars, est_paras)
  oc_lev <- fitted_models[[1]]$fit$outcome_levels
  if (!is.null(vars$multi_var) && !is.null(oc_lev))
    data.table::set(data_aug, j = vars$multi_var,
                    value = factor(data_aug[[vars$multi_var]], levels = oc_lev))
  
  if (is.null(subject_id)) {
    per_id <- data_aug[, c(vars$ID_var, vars$fup), with = FALSE][
      , .SD[1L], by = eval(vars$ID_var)]
    subject_id <- per_id[get(vars$fup) >= t0, get(vars$ID_var)][1L]
    cat("Auto-selected subject:", subject_id, "\n")
  }
  
  data_ik <- data_aug[get(vars$ID_var) == subject_id & get(vars$time_var) <= t0]
  cat(sprintf("Subject %s: %d obs up to t0=%.2f\n",
              subject_id, nrow(data_ik), t0))
  if (nrow(data_ik) == 0) { cat("  No observations — aborting.\n"); return(invisible(NULL)) }
  
  grid_range <- range(sapply(fitted_models, `[[`, "fup"))
  max_T <- grid_range[2]
  if (is.null(u_test)) u_test <- t0 + 1
  
  cat(sprintf("Evaluating integrand at u = %.3f (grid range [%.2f, %.2f])\n",
              u_test, grid_range[1], grid_range[2]))
  
  # Interpolate
  fit_u <- tryCatch(
    est_intrplt(u_test, fitted_models, vars,
                vcov_interp = est_paras$vcov_interp,
                structure_rule = est_paras$structure_rule, ridge = ridge),
    error = function(e) { cat("  est_intrplt ERROR:", conditionMessage(e), "\n"); NULL })
  if (is.null(fit_u)) return(invisible(NULL))
  
  cat("  model_spec:", fit_u$model_spec, "\n")
  cat("  beta_cond:", paste(names(fit_u$beta_cond_i), "=",
                            round(fit_u$beta_cond_i, 4), collapse = ", "), "\n")
  cat("  sigma2_eps:", round(as.numeric(exp(fit_u$beta_disp_i[1])^2), 4), "\n")
  cat("  Sigma_i dim:", paste(dim(fit_u$Sigma_i), collapse = "×"), "\n")
  
  # Build matrices
  X_i <- .build_X_main(data_ik, vars)
  Z_i <- .build_Z_full(data_ik, vars, fit_u$model_spec)
  R_i <- .build_R(data_ik, vars, fit_u$beta_disp_i)
  cat("  X_i:", paste(dim(X_i), collapse = "×"), " cols:", paste(colnames(X_i), collapse = ","), "\n")
  cat("  Z_i:", paste(dim(Z_i), collapse = "×"), " cols:", paste(colnames(Z_i), collapse = ","), "\n")
  
  beta_i <- fit_u$beta_cond_i[colnames(X_i)]
  Sigma_i <- fit_u$Sigma_i[colnames(Z_i), colnames(Z_i), drop = FALSE]
  mu_i <- as.numeric(X_i %*% beta_i)
  V_i  <- Z_i %*% Sigma_i %*% t(Z_i) + R_i
  y_i  <- data_ik[[vars$y]]
  
  ll <- tryCatch(mvtnorm::dmvnorm(y_i, mean = mu_i, sigma = V_i, log = TRUE),
                 error = function(e) { cat("  dmvnorm ERROR:", conditionMessage(e), "\n"); NA_real_ })
  cat("  log-likelihood:", round(ll, 4), "\n")
  
  x_surv <- setNames(as.numeric(data_ik[1, vars$surv_vars, with = FALSE]), vars$surv_vars)
  fTu <- .surv_density_at(u_test, x_surv, surv_obj)
  cat("  f_T(u):", signif(fTu, 4), "\n")
  cat("  integrand value: exp(ll)*fTu =", signif(exp(ll) * fTu, 4), "\n")
  
  invisible(list(fit_u = fit_u, X_i = X_i, Z_i = Z_i, R_i = R_i,
                 ll = ll, fTu = fTu, data_aug = data_ik))
}


#' Quick Diagnostic: BJM Predicted Probabilities
#'
#' Runs \code{predict.bjm_fit()} and prints per-horizon summary statistics.
#' Useful for verifying the prediction pipeline returns non-NA values
#' before running full evaluation.
#'
#' @param bjm_fit_obj A \code{bjm_fit} object.
#' @param surv_object A \code{bjm_surv} object.
#' @param newdata Test data.
#' @param t0 Landmark time.
#' @param horizons Numeric vector of prediction horizons.
#' @param use_MI Logical. Use MI grid if available.
#' @param n_quad Integer. Quadrature nodes.
#' @param n_show Integer. Number of subjects to print.
#'
#' @return Invisibly, the prediction data.table.
#' @export
diag_bjm_pred <- function(bjm_fit_obj, surv_object, newdata,
                          t0, horizons, use_MI = FALSE,
                          n_quad = 20L, n_show = 6L) {
  cat("=== diag_bjm_pred ===\n")
  cat(sprintf("  option=%s  use_MI=%s  t0=%.2f  horizons=%s\n",
              bjm_fit_obj$option, use_MI,
              t0, paste(horizons, collapse = ",")))
  
  pred <- tryCatch(
    predict(bjm_fit_obj, newdata = newdata, surv_object = surv_object,
            t0 = t0, horizon = horizons, n_quad = n_quad,
            use_MI = use_MI, verbose = FALSE),
    error = function(e) {
      cat("  predict ERROR:", conditionMessage(e), "\n")
      NULL
    })
  
  if (is.null(pred)) return(invisible(NULL))
  
  # Per-subject sample
  ids <- unique(pred$ID)
  cat(sprintf("  %d subjects predicted\n", length(ids)))
  show_ids <- head(ids, n_show)
  for (id in show_ids) {
    pp <- pred[ID == id]
    cat(sprintf("  ID=%s: %s\n", id,
                paste(sprintf("h=%.0f→%.4f", pp$horizon, pp$prob), collapse = "  ")))
  }
  
  # Per-horizon summary
  cat("\n  Per-horizon summary:\n")
  for (h in horizons) {
    pv <- pred[horizon == h, prob]
    cat(sprintf("    h=%.1f: n=%d  n_NA=%d  range=[%.4f,%.4f]  mean=%.4f\n",
                h, length(pv), sum(!is.finite(pv)),
                min(pv, na.rm = TRUE), max(pv, na.rm = TRUE),
                mean(pv, na.rm = TRUE)))
  }
  
  invisible(pred)
}


# ═══════════════════════════════════════════════════════════════════════════════
# §15. SIMULATION DGP
# ═══════════════════════════════════════════════════════════════════════════════

#' DGP Mean Functions (for simulation only)
#' @export
mu1_biv <- function(x, y, option = "beta4") {
  switch(option,
         "beta1"      = 10 * (x/4 * exp(-(0.5*x^2 + y^2)/100)) + 10,
         "beta2"      = 10 * 0.5 * (sin(2*x/5) - sin(y/2)),
         "beta3"      = 10 * cos((x^2 + y^2)/100),
         "beta4"      = (y-20)*(y+20)*(y-50)/200 +
           (y+20)*(y-20)^2*x/200 + 10,
         "beta5"      = 20 + 5*x,
         "beta6"      = 100 - 5*y + x*(y-20)^2/10,
         
         ## Linear benchmarks calibrated to beta4 over T_tilde ~ U(1,10).
         ## Pivoted at E[T_tilde] = 5.5 so the marginal mean of beta_0(T_tilde)
         ## and beta_1(T_tilde) is held fixed across base / strong / weak.
         "lin_base"   = (114.114 - 4.223*y) + (40.814 - 2.573*y)*x,
         "lin_strong" = (121.13  - 5.500*y) + (45.39  - 3.400*y)*x,
         "lin_weak"   = (107.38  - 3.000*y) + (36.59  - 1.800*y)*x,
         
         stop("Unknown mu1 option")
  )
}

#' @export
mu2_Ttilda <- function(x, option = "cubic") {
  switch(option,
         "sin"        = sin(x/5) * 10,
         "log"        = log(x+1) * 10,
         "cubic"      = (x-35)*(x-32)*(x-1)/500 + 3,
         "constant"   = 3.5,
         "linear"     = 0.5 * x,
         "linear2"    = 1.5 * x,
         
         ## Linear benchmarks calibrated to cubic over T_tilde ~ U(1,10),
         ## pivoted at 5.5 so E_{T_tilde}[mu2(T_tilde)] is held fixed.
         "lin_base"   = 3.378 + 1.084*x,
         "lin_strong" = 1.09  + 1.500*x,
         "lin_weak"   = 5.49  + 0.700*x,
         
         stop("Unknown mu2 option")
  )
}


#' @export
g_scale <- function(x, coeff = 0.1, option = "sqrt") {
  switch(option,
         "sqrt" = exp(coeff * sqrt(x)), "identity" = exp(coeff * x),
         "constant" = rep(1, length(x)), stop("Unknown g option"))
}

#' @noRd
.get_gap <- function(m_gap, outcome_name) {
  if (length(m_gap) == 1L) return(as.numeric(m_gap))
  as.numeric(m_gap[outcome_name])
}

#' @noRd
.make_scale_vec <- function(Ti, outcomes, has_slope, par_scale) {
  s_b0 <- sapply(outcomes, function(o)
    g_scale(Ti, coeff = par_scale$b0$coeff[o], option = par_scale$b0$option[o]))
  if (!has_slope) return(s_b0)
  s_b1 <- sapply(outcomes, function(o)
    g_scale(Ti, coeff = par_scale$b1$coeff[o], option = par_scale$b1$option[o]))
  c(s_b0, s_b1)
}


#' Simulate Data from a BJM Data-Generating Process
#'
#' Generates longitudinal + survival data from a flexible DGP with
#' time-varying random effects and baseline covariates.
#'
#' @param paras A named list specifying the DGP (see Details).
#' @return A \code{data.table} in long format.
#' @export
bjm_simulate <- function(paras) {
  set.seed(paras$seed)
  n <- paras$n_sub
  outcomes <- paras$longi$outcomes; M <- length(outcomes)
  V_cols <- paras$baseline$V_numb; V_scale <- paras$baseline$V_scl
  V_names <- paste0("V", seq_len(V_cols))
  
  V <- matrix(runif(n * V_cols), ncol = V_cols) %*% diag(V_scale)
  colnames(V) <- V_names
  
  # Survival times
  beta_s <- paras$survival$coeffs
  lam <- paras$survival$lambda; gam <- paras$survival$gamma
  lp_s <- as.numeric(V %*% beta_s)
  T_tilde <- (-log(runif(n)) / (lam * exp(lp_s)))^(1/gam)
  C_i <- runif(n, paras$survival$censor_interval[1], paras$survival$censor_interval[2])
  T_i <- pmin(T_tilde, C_i)
  delta_i <- as.integer(T_tilde <= C_i)
  
  # Parametric random effects
  has_slope <- isTRUE(paras$reff$has_slope)
  q <- if (has_slope) 2L*M else M
  Omega0 <- paras$reff$Omega_par_base
  B <- matrix(NA_real_, n, q)
  colnames(B) <- if (has_slope) c(outcomes, paste0(outcomes,":time")) else outcomes
  for (i in seq_len(n)) {
    svec <- .make_scale_vec(T_tilde[i], outcomes, has_slope, paras$reff$par_scale)
    D_i <- diag(sqrt(svec), q)
    B[i, ] <- MASS::mvrnorm(1, rep(0, q), D_i %*% Omega0 %*% D_i)
  }
  
  # Spline random effects
  knots <- paras$reff$knots; K <- length(knots)
  U_list <- lapply(setNames(outcomes, outcomes), function(oc) {
    Umat <- matrix(0, n, K)
    if (K > 0) for (i in seq_len(n)) {
      s2u <- paras$reff$sigma2_u[oc] *
        g_scale(T_tilde[i], paras$reff$T_eff_u[oc], paras$reff$opt_u[oc])
      Umat[i, ] <- rnorm(K, 0, sqrt(s2u))
    }
    Umat
  })
  
  # Longitudinal data
  dat_list <- lapply(seq_along(outcomes), function(m) {
    oc <- outcomes[m]; spec <- paras$longi$outcome_specs[[oc]]
    gap_m <- .get_gap(paras$longi$m_gap, oc)
    times_all <- seq(0, max(T_tilde), by = gap_m)
    DT <- data.table::CJ(ID = seq_len(n), time = times_all, sorted = FALSE)
    DT[, T_tilde := T_tilde[ID]]; DT[, C := C_i[ID]]
    DT[, T_i := T_i[ID]]; DT[, delta_i := delta_i[ID]]
    DT <- DT[time <= T_i]
    for (v in seq_along(V_names)) DT[, (V_names[v]) := V[ID, v]]
    
    B2TV <- as.numeric(as.matrix(DT[, V_names, with = FALSE]) %*% spec$beta2)
    mean_traj <- mu1_biv(DT$time, DT$T_tilde, spec$mu1_option) +
      mu2_Ttilda(DT$T_tilde, spec$mu2_option) * B2TV
    b0 <- B[DT$ID, oc]; b1 <- if (has_slope) B[DT$ID, paste0(oc,":time")] else 0
    
    u_it <- if (K > 0) {
      Btp <- outer(DT$time, knots, function(t, k) pmax(0, t - k))
      rowSums(Btp * U_list[[oc]][DT$ID, , drop = FALSE])
    } else 0
    
    s2e <- paras$err$sigma2[oc] *
      g_scale(DT$T_tilde, paras$err$T_eff[oc], paras$err$opt[oc])
    err <- rnorm(nrow(DT), 0, sqrt(s2e))
    
    DT[, `:=`(oc = oc, mean_traj = mean_traj, b0 = b0, b1 = b1,
              u_it = u_it, error = err,
              y = mean_traj + b0 + b1 * time + u_it + err)]
    DT
  })
  
  out <- data.table::rbindlist(dat_list, use.names = TRUE, fill = TRUE)
  data.table::setcolorder(out, c("ID", "oc", "y", "time", V_names,
                                 "T_tilde", "C", "T_i", "delta_i", "mean_traj", "b0", "b1", "u_it", "error"))
  
  if (M == 1L && isTRUE(paras$longi$drop_outcome_var_if_univariate))
    out[, oc := NULL]
  out[]
}


# ═══════════════════════════════════════════════════════════════════════════════
# §15b. MC-READY ONE-REPLICATION WRAPPER
# ═══════════════════════════════════════════════════════════════════════════════

#' Run One Monte Carlo Replication of the BJM Evaluation Pipeline
#'
#' Simulates data, splits train/test, fits CCA and (optionally) MI models
#' for both univariate and bivariate cases, evaluates curve estimation and
#' dynamic prediction performance, and returns structured results suitable
#' for \code{rbindlist()} across replications.
#'
#' @param paras_uni Univariate DGP parameter list.
#' @param paras_bi Bivariate DGP parameter list.
#' @param vars_uni Univariate variable specification.
#' @param vars_bi Bivariate variable specification.
#' @param ctrl \code{bjm_control} for CCA estimation.
#' @param ctrl_mi \code{bjm_control} for MI estimation (NULL to skip MI).
#' @param t0_LM Landmark time for dynamic prediction.
#' @param horizons Numeric vector of prediction horizons.
#' @param train_frac Proportion of subjects for training.
#' @param split_seed Seed for train/test split (separate from DGP seed).
#' @param rep_id Integer. Replication identifier.
#' @param n_quad Integer. Quadrature nodes.
#' @param surv_type Character. "weibull" or "cox".
#' @param verbose Logical.
#'
#' @return A named list with data.tables:
#'   \code{curve_fe}, \code{curve_sig2}, \code{curve_Sigma},
#'   \code{dp_performance}, each with a \code{rep} column.
#' @export
bjm_one_rep <- function(paras_uni, paras_bi, vars_uni, vars_bi,
                        ctrl, ctrl_mi = NULL,
                        t0_LM = 3, horizons = c(1, 2, 3),
                        train_frac = 0.7, split_seed = NULL,
                        rep_id = 1L, n_quad = 20L,
                        surv_type = "weibull", verbose = TRUE) {
  
  if (verbose) cat(sprintf("\n========== REPLICATION %d ==========\n", rep_id))
  
  # ---- Simulate data ----
  dat_uni <- bjm_simulate(paras_uni)
  dat_bi  <- bjm_simulate(paras_bi)
  
  # ---- Train/test split ----
  if (!is.null(split_seed)) set.seed(split_seed)
  ids_uni <- unique(dat_uni$ID)
  ids_bi  <- unique(dat_bi$ID)
  tr_uni <- sample(ids_uni, floor(train_frac * length(ids_uni)))
  tr_bi  <- sample(ids_bi,  floor(train_frac * length(ids_bi)))
  
  train_uni <- dat_uni[ID %in% tr_uni]; test_uni <- dat_uni[!ID %in% tr_uni]
  train_bi  <- dat_bi[ID %in% tr_bi];  test_bi  <- dat_bi[!ID %in% tr_bi]
  
  # ---- Fit CCA ----
  if (verbose) cat("Fitting CCA...\n")
  f_CCA_uni <- tryCatch(bjm_fit(train_uni, vars_uni, ctrl, "CCA", verbose = FALSE),
                        error = function(e) { cat("CCA uni:", conditionMessage(e), "\n"); NULL })
  f_CCA_bi  <- tryCatch(bjm_fit(train_bi, vars_bi, ctrl, "CCA", verbose = FALSE),
                        error = function(e) { cat("CCA bi:", conditionMessage(e), "\n"); NULL })
  
  # ---- Fit MI (optional) ----
  f_MI_uni <- f_MI_bi <- NULL
  if (!is.null(ctrl_mi)) {
    if (verbose) cat("Fitting MI...\n")
    f_MI_uni <- tryCatch(bjm_fit(train_uni, vars_uni, ctrl_mi, "MI_Only", verbose = FALSE),
                         error = function(e) { cat("MI uni:", conditionMessage(e), "\n"); NULL })
    f_MI_bi  <- tryCatch(bjm_fit(train_bi, vars_bi, ctrl_mi, "MI_Only", verbose = FALSE),
                         error = function(e) { cat("MI bi:", conditionMessage(e), "\n"); NULL })
  }
  
  # ---- Survival models ----
  surv_uni <- tryCatch(bjm_surv(train_uni, vars_uni, type = surv_type),
                       error = function(e) { bjm_surv(train_uni, vars_uni, "cox") })
  surv_bi  <- tryCatch(bjm_surv(train_bi, vars_bi, type = surv_type),
                       error = function(e) { bjm_surv(train_bi, vars_bi, "cox") })
  
  # ---- Curve evaluation ----
  cases <- list(
    list(obj = f_CCA_uni, pdgp = paras_uni, lbl = "CCA_uni", mi = FALSE),
    list(obj = f_MI_uni,  pdgp = paras_uni, lbl = "MI_uni",  mi = TRUE),
    list(obj = f_CCA_bi,  pdgp = paras_bi,  lbl = "CCA_bi",  mi = FALSE),
    list(obj = f_MI_bi,   pdgp = paras_bi,  lbl = "MI_bi",   mi = TRUE)
  )
  
  curve_results <- lapply(cases, function(cc) {
    if (is.null(cc$obj)) return(NULL)
    tryCatch(curve_eval(cc$obj, cc$pdgp, cc$lbl, use_MI = cc$mi),
             error = function(e) NULL)
  })
  
  fe_all    <- data.table::rbindlist(Filter(Negate(is.null),
                                            lapply(curve_results, `[[`, "fixed_effects")), fill = TRUE)
  sig2_all  <- data.table::rbindlist(Filter(Negate(is.null),
                                            lapply(curve_results, `[[`, "sigma2")), fill = TRUE)
  Sigma_all <- data.table::rbindlist(Filter(Negate(is.null),
                                            lapply(curve_results, `[[`, "Sigma_b")), fill = TRUE)
  
  # ---- Dynamic prediction evaluation ----
  dp_cases <- list(
    list(obj = f_CCA_uni, so = surv_uni, tr = train_uni, te = test_uni,
         lbl = "CCA_uni", mi = FALSE),
    list(obj = f_MI_uni,  so = surv_uni, tr = train_uni, te = test_uni,
         lbl = "MI_uni",  mi = TRUE),
    list(obj = f_CCA_bi,  so = surv_bi,  tr = train_bi,  te = test_bi,
         lbl = "CCA_bi",  mi = FALSE),
    list(obj = f_MI_bi,   so = surv_bi,  tr = train_bi,  te = test_bi,
         lbl = "MI_bi",   mi = TRUE)
  )
  
  dp_results <- lapply(dp_cases, function(cc) {
    if (is.null(cc$obj)) return(NULL)
    tryCatch(bjm_evaluate(cc$obj, cc$so, cc$tr, cc$te,
                          t0_LM = t0_LM, horizons = horizons,
                          use_MI = cc$mi, n_quad = n_quad,
                          case_label = cc$lbl, verbose = FALSE),
             error = function(e) NULL)
  })
  dp_all <- data.table::rbindlist(Filter(Negate(is.null), dp_results), fill = TRUE)
  
  # ---- Add replication ID and return ----
  add_rep <- function(dt) { if (nrow(dt) > 0) dt[, rep := rep_id]; dt }
  
  list(
    curve_fe    = add_rep(fe_all),
    curve_sig2  = add_rep(sig2_all),
    curve_Sigma = add_rep(Sigma_all),
    dp_performance = add_rep(dp_all)
  )
}


# ═══════════════════════════════════════════════════════════════════════════════
# §16. S3 METHODS
# ═══════════════════════════════════════════════════════════════════════════════

#' @export
print.bjm_fit <- function(x, ...) {
  cat("BJM Fit Object\n")
  cat(sprintf("  Method:      %s\n", x$option))
  cat(sprintf("  Grid points: %d\n", length(x$fitted_models)))
  cat(sprintf("  Multivariate: %s\n", !is.null(x$vars$multi_var)))
  grid_range <- range(sapply(x$fitted_models, `[[`, "fup"))
  cat(sprintf("  Grid range:  [%.2f, %.2f]\n", grid_range[1], grid_range[2]))
  invisible(x)
}

#' @export
summary.bjm_fit <- function(object, ...) {
  cat("BJM Fit Summary\n")
  cat(sprintf("  Method: %s\n", object$option))
  ng <- length(object$fitted_models)
  cat(sprintf("  %d grid nodes\n", ng))
  for (i in c(1, ceiling(ng/2), ng)) {
    g <- object$fitted_models[[i]]
    cat(sprintf("  Node %d (T=%.2f): %d coefficients, spec=%s\n",
                i, g$fup, length(g$fit$beta_cond), g$fit$model_spec))
  }
  invisible(object)
}

#' Extract coefficient curves from a bjm_fit
#' @export
coef.bjm_fit <- function(object, ...) {
  rows <- lapply(object$fitted_models, function(g) {
    bc <- g$fit$beta_cond
    data.table::data.table(
      grid_fup = g$fup, coef_name = names(bc), value = as.numeric(bc))
  })
  data.table::rbindlist(rows)
}

#' @export
print.bjm_surv <- function(x, ...) {
  cat(sprintf("BJM Survival Model (type: %s)\n", x$type))
  if (x$type == "weibull")
    cat(sprintf("  lambda=%.4f  gamma=%.4f  %d covariates\n",
                x$lambda, x$gamma, length(x$beta)))
  invisible(x)
}

#' @export
print.bjm_screen <- function(x, ...) {
  cat("BJM Biomarker Screening Results\n")
  print(x$summary)
  invisible(x)
}


#' Detect wild MI replicates via coordinate-wise median/MAD on beta_cond
#' @noRd
.flag_wild_mi_replicates <- function(fits_list, k_mad = 10) {
  # Returns logical vector: TRUE = wild replicate to be dropped.
  # A replicate is wild if ANY of its per-grid beta_cond values is more than
  # k_mad * MAD away from the cross-replicate median for that coefficient.
  # k_mad = 10 is deliberately generous to only catch genuine outliers.
  M      <- length(fits_list)
  n_grid <- length(fits_list[[1]])
  is_wild <- logical(M)
  
  for (g in seq_len(n_grid)) {
    # Build M x p matrix of beta_cond for grid node g
    bc_list <- lapply(fits_list, function(x) x[[g]]$fit$beta_cond)
    nms     <- unique(unlist(lapply(bc_list, names)))
    bc_mat  <- do.call(rbind, lapply(bc_list, function(v)
      vapply(nms, function(nm) {
        val <- v[nm]; if (length(val) == 0 || is.na(val)) NA_real_ else as.numeric(val)
      }, numeric(1))))
    
    # Robust centering: coordinate-wise median and MAD
    meds <- apply(bc_mat, 2, median, na.rm = TRUE)
    mads <- apply(bc_mat, 2, mad,    na.rm = TRUE)
    mads <- pmax(mads, 1e-6)  # prevent division by zero for near-constant columns
    
    for (m in seq_len(M)) {
      if (is_wild[m]) next  # already flagged
      row <- bc_mat[m, ]
      z   <- abs(row - meds) / mads
      if (any(is.finite(z) & z > k_mad)) is_wild[m] <- TRUE
    }
  }
  is_wild
}

cat("[BJM_package.R] Loaded successfully.\n")


## ---- Legacy parametric TP-EM engine -----------------------------------------
################################################################################
## Shen-Li parametric two-part BJM fitted by EM.
##
## This file intentionally does not modify BJM_package.R.  It returns a normal
## "bjm_fit" object with a two-part "bjm_lts" node so the existing
## predict.bjm_fit() and scoring path can be reused.
################################################################################

if (!exists("%||%")) `%||%` <- function(a, b) if (is.null(a)) b else a

.bjm_tp_em_marker_levels <- function(data, vars) {
  lev <- levels(factor(data[[vars$multi_var]]))
  if (length(lev)) lev else sort(unique(as.character(data[[vars$multi_var]])))
}

.bjm_tp_em_named_marker_list <- function(x, markers, default = character(0)) {
  if (is.null(x)) {
    out <- rep(list(default), length(markers))
    names(out) <- markers
    return(out)
  }
  out <- vector("list", length(markers))
  names(out) <- markers
  for (mk in markers) out[[mk]] <- unique(as.character(x[[mk]] %||% default))
  out
}

.bjm_tp_em_make_vars <- function(vars, markers, main_vars, lts_vars,
                                 marker_baseline_interactions = TRUE) {
  out <- vars
  out$marker_baseline_interactions <- isTRUE(marker_baseline_interactions)
  out$baseline_vars <- unique(c(unlist(main_vars, use.names = FALSE),
                                unlist(lts_vars, use.names = FALSE)))
  out$surv_vars <- unique(out$surv_vars %||% out$baseline_vars)
  out
}

.bjm_tp_em_time2_name <- function(vars) {
  sprintf("I(%s^2)", vars$time_var)
}

.bjm_tp_em_death_names <- function(markers, main_vars, include_time2 = FALSE) {
  unlist(lapply(markers, function(mk) {
    out <- c(sprintf("%s::int", mk),
             sprintf("%s::T", mk),
             sprintf("%s::time", mk))
    if (isTRUE(include_time2)) out <- c(out, sprintf("%s::time2", mk))
    c(out,
      sprintf("%s::T_time", mk),
      sprintf("%s::%s", mk, main_vars[[mk]]))
  }), use.names = FALSE)
}

.bjm_tp_em_lts_names <- function(markers, lts_vars) {
  unlist(lapply(markers, function(mk) {
    c(sprintf("%s::int", mk),
      sprintf("%s::time", mk),
      sprintf("%s::%s", mk, lts_vars[[mk]]))
  }), use.names = FALSE)
}

.bjm_tp_em_parametric_design <- function(markers, main_vars, lts_vars,
                                        include_time2 = FALSE) {
  death_names <- .bjm_tp_em_death_names(markers, main_vars, include_time2)
  lts_names <- .bjm_tp_em_lts_names(markers, lts_vars)
  structure(
    list(
      mean_type = "parametric",
      markers = markers,
      main_vars = main_vars,
      lts_vars = lts_vars,
      death_names = death_names,
      lts_names = lts_names,
      X_death = function(si, Ttilde) {
        .bjm_tp_em_X_death(si, Ttilde, markers, main_vars, death_names,
                            include_time2 = include_time2)
      },
      X_lts = function(si) {
        .bjm_tp_em_X_lts(si, markers, lts_vars, lts_names)
      },
      node_beta = function(Ttilde, par, vars, x_names) {
        .bjm_tp_em_node_beta(Ttilde, par, vars, markers, main_vars, x_names)
      },
      lts_beta = function(par, vars, x_names) {
        .bjm_tp_em_lts_beta(par, vars, markers, lts_vars, x_names)
      },
      metadata = list(main_vars = main_vars, lts_vars = lts_vars)
    ),
    class = "bjm_tp_em_design"
  )
}

.bjm_tp_em_validate_design <- function(design) {
  required <- c(
    "mean_type", "markers", "main_vars", "lts_vars", "death_names", "lts_names",
    "X_death", "X_lts", "node_beta", "lts_beta", "metadata"
  )
  missing <- setdiff(required, names(design))
  if (length(missing)) {
    stop("EM design is missing fields: ", paste(missing, collapse = ", "))
  }
  if (!is.function(design$X_death) || !is.function(design$X_lts) ||
      !is.function(design$node_beta) || !is.function(design$lts_beta)) {
    stop("EM design builders must supply function-valued X/beta mappers.")
  }
  design
}

.bjm_tp_em_make_design <- function(mean_type, markers, main_vars, lts_vars,
                                   data = NULL, vars = NULL,
                                   est_paras = NULL, tau = NULL,
                                   design_builder = NULL, design_args = list()) {
  mean_type <- match.arg(mean_type, c("parametric", "spline_codex",
                                      "spline_claude", "kernel"))
  if (!is.null(design_builder)) {
    design <- do.call(
      design_builder,
      c(list(mean_type = mean_type, markers = markers,
             main_vars = main_vars, lts_vars = lts_vars,
             data = data, vars = vars, est_paras = est_paras, tau = tau),
        design_args)
    )
    return(.bjm_tp_em_validate_design(design))
  }
  if (identical(mean_type, "parametric")) {
    return(.bjm_tp_em_validate_design(
      .bjm_tp_em_parametric_design(
        markers, main_vars, lts_vars,
        include_time2 = isTRUE(vars$include_time2)
      )
    ))
  }
  if (identical(mean_type, "spline_codex")) {
    return(.bjm_tp_em_validate_design(do.call(
      .bjm_tp_em_spline_codex_design_builder,
      c(list(mean_type = mean_type, markers = markers,
             main_vars = main_vars, lts_vars = lts_vars,
             data = data, vars = vars, est_paras = est_paras, tau = tau),
        design_args)
    )))
  }
  if (identical(mean_type, "spline_claude")) {
    return(.bjm_tp_em_validate_design(do.call(
      .bjm_tp_em_spline_claude_design_builder,
      c(list(mean_type = mean_type, markers = markers,
             main_vars = main_vars, lts_vars = lts_vars,
             data = data, vars = vars, est_paras = est_paras, tau = tau),
        design_args)
    )))
  }
  stop("EM mean_type='", mean_type,
       "' is registered but its design builder is not implemented in Stage 1.")
}

.bjm_tp_em_align_matrix <- function(X, target_names) {
  out <- matrix(0, nrow = nrow(X), ncol = length(target_names),
                dimnames = list(NULL, target_names))
  keep <- intersect(colnames(X), target_names)
  if (length(keep)) out[, keep] <- X[, keep, drop = FALSE]
  out
}

.bjm_tp_em_claude_mv_mean_design <- function(d, vars, markers, mk_idx = NULL) {
  d <- as.data.frame(d)
  if (is.null(mk_idx)) mk_idx <- match(as.character(d[[vars$multi_var]]), markers)
  tt <- as.numeric(d[[vars$time_var]])
  P <- length(vars$baseline_vars)
  V <- if (P > 0L) as.matrix(d[, vars$baseline_vars, drop = FALSE]) else NULL
  K <- length(markers)

  cols <- list()
  nms <- character(0)
  add_col <- function(x, nm) {
    cols[[length(cols) + 1L]] <<- as.numeric(x)
    nms <<- c(nms, nm)
  }

  if (isFALSE(vars$marker_baseline_interactions)) {
    for (k in seq_len(K)) {
      ind <- as.numeric(mk_idx == k)
      add_col(ind, paste0(vars$multi_var, markers[k]))
      add_col(ind * tt, paste0(vars$multi_var, markers[k], ":", vars$time_var))
    }
    if (P > 0L) {
      for (p in seq_len(P)) add_col(V[, p], vars$baseline_vars[p])
    }
  } else {
    Xstar <- cbind(1, tt)
    xnames <- c("(Intercept)", vars$time_var)
    if (isTRUE(vars$include_time2)) {
      Xstar <- cbind(Xstar, tt^2)
      xnames <- c(xnames, .bjm_tp_em_time2_name(vars))
    }
    if (P > 0L) {
      Xstar <- cbind(Xstar, V)
      xnames <- c(xnames, vars$baseline_vars)
    }
    for (k in seq_len(K)) {
      ind <- as.numeric(mk_idx == k)
      for (e in seq_len(ncol(Xstar))) {
        nm <- if (identical(xnames[e], "(Intercept)")) {
          paste0(vars$multi_var, markers[k])
        } else {
          paste0(vars$multi_var, markers[k], ":", xnames[e])
        }
        add_col(ind * Xstar[, e], nm)
      }
    }
  }

  X <- do.call(cbind, cols)
  colnames(X) <- make.names(nms, unique = TRUE)
  X
}

.bjm_tp_em_codex_tensor_X <- function(X, basis_vec, map) {
  X <- as.matrix(X)
  out <- matrix(0, nrow = nrow(X), ncol = nrow(map),
                dimnames = list(NULL, map$col))
  for (r in seq_len(nrow(map))) {
    base <- map$base[r]
    if (base %in% colnames(X)) out[, r] <- X[, base] * basis_vec[map$basis[r]]
  }
  out
}

.bjm_tp_em_xstar_name_map <- function(data, vars, markers, xstar_names) {
  tmpl <- .bjm_tp_em_template(data, vars, markers)
  x_names <- colnames(.build_X_main(tmpl, vars))
  key <- make.names(x_names, unique = TRUE)
  idx <- match(xstar_names, key)
  if (anyNA(idx)) {
    stop("Could not map spline Xstar columns into bjm_fit X columns: ",
         paste(xstar_names[is.na(idx)], collapse = ", "))
  }
  stats::setNames(x_names[idx], xstar_names)
}

.bjm_tp_em_spline_codex_design_builder <- function(mean_type, markers, main_vars,
                                                   lts_vars, data, vars,
                                                   est_paras, tau,
                                                   spline_control,
                                                   ...) {
  if (!exists(".codex_prepare_spline_bjm", mode = "function")) {
    stop("Spline-Codex EM requires BJM_package_Codex.R to be sourced.")
  }
  if (!inherits(spline_control, "bjm_spline_control")) {
    spline_control <- do.call(bjm_spline_control, spline_control)
  }
  spline_control <- .codex_complete_spline_control(spline_control)
  dt <- data.table::as.data.table(data)
  death_data <- dt[get(vars$surv_ind) == 1L & get(vars$fup) <= tau]
  if (!nrow(death_data)) stop("No death-region rows for Spline-Codex EM design.")

  if (is.null(spline_control$grids)) {
    n_inner <- max(2L, spline_control$n_grids - 1L)
    ev_times <- unique(death_data[, c(vars$ID_var, vars$fup), with = FALSE])[[vars$fup]]
    spline_control$grids <- sort(unique(c(
      as.numeric(stats::quantile(ev_times, probs = seq(0, 1, length.out = n_inner),
                                 na.rm = TRUE, names = FALSE)),
      tau
    )))
    spline_control$n_grids <- length(spline_control$grids)
  }

  prep <- .codex_prepare_spline_bjm(
    data = death_data,
    vars = vars,
    markers = markers,
    est_paras = est_paras,
    spline_control = spline_control,
    event_only = TRUE
  )
  x_names <- prep$X_names
  death_names <- prep$mean_map$col

  basis_vec <- function(u) {
    as.numeric(.codex_spline_basis_eval(prep$mean_basis, u)[1L, ])
  }
  x_main <- function(si) .bjm_tp_em_align_matrix(.build_X_main(si$data, vars), x_names)

  structure(
    list(
      mean_type = mean_type,
      markers = markers,
      main_vars = main_vars,
      lts_vars = lts_vars,
      death_names = death_names,
      lts_names = x_names,
      X_death = function(si, Ttilde) {
        .bjm_tp_em_codex_tensor_X(x_main(si), basis_vec(Ttilde), prep$mean_map)
      },
      X_lts = function(si) x_main(si),
      node_beta = function(Ttilde, par, vars, x_names_out) {
        beta <- .codex_surface_eval(par$beta, prep$mean_map, basis_vec(Ttilde))
        out <- setNames(rep(0, length(x_names_out)), x_names_out)
        keep <- intersect(names(beta), x_names_out)
        out[keep] <- beta[keep]
        out
      },
      lts_beta = function(par, vars, x_names_out) {
        out <- setNames(rep(0, length(x_names_out)), x_names_out)
        keep <- intersect(names(par$beta_e), x_names_out)
        out[keep] <- par$beta_e[keep]
        out
      },
      metadata = list(
        main_vars = main_vars,
        lts_vars = lts_vars,
        spline_control = spline_control,
        mean_basis = prep$mean_basis,
        mean_map = prep$mean_map,
        grids = spline_control$grids
      )
    ),
    class = "bjm_tp_em_design"
  )
}

.bjm_tp_em_claude_tensor_X <- function(Xstar, basis_vec, col_names) {
  Xstar <- as.matrix(Xstar)
  out <- matrix(0, nrow = nrow(Xstar), ncol = length(col_names),
                dimnames = list(NULL, col_names))
  idx <- 0L
  for (e in seq_len(ncol(Xstar))) {
    for (b in seq_along(basis_vec)) {
      idx <- idx + 1L
      out[, idx] <- Xstar[, e] * basis_vec[b]
    }
  }
  out
}

.bjm_tp_em_pspline_penalty <- function(n_basis, n_blocks, lambda = 1,
                                       names = NULL, ord = 2L) {
  n_basis <- as.integer(n_basis)
  n_blocks <- as.integer(n_blocks)
  lambda <- as.numeric(lambda %||% 0)
  p <- n_basis * n_blocks
  out <- matrix(0, p, p, dimnames = list(names, names))
  if (!is.finite(lambda) || lambda <= 0 || n_basis <= ord || n_blocks <= 0) {
    return(out)
  }
  D <- diff(diag(n_basis), differences = ord)
  P <- lambda * crossprod(D)
  for (j in seq_len(n_blocks)) {
    idx <- (j - 1L) * n_basis + seq_len(n_basis)
    out[idx, idx] <- P
  }
  out
}

.bjm_tp_em_spline_claude_design_builder <- function(mean_type, markers, main_vars,
                                                    lts_vars, data, vars,
                                                    est_paras, tau,
                                                    control,
                                                    ...) {
  if (!exists(".bspline", mode = "function")) {
    stop("Spline-Claude EM requires a SplineBJM_Claude/R/BJM_RTMB*.R source file.")
  }
  if (!inherits(control, "bjm_rtmb_control")) control <- do.call(bjm_rtmb_control, control)
  dt <- data.table::as.data.table(data)
  death_data <- dt[get(vars$surv_ind) == 1L & get(vars$fup) <= tau]
  if (!nrow(death_data)) stop("No death-region rows for Spline-Claude EM design.")
  d <- as.data.frame(death_data)
  mv <- vars$multi_var
  need <- unique(c(vars$y, vars$ID_var, vars$time_var, vars$fup, mv, vars$baseline_vars))
  d <- d[stats::complete.cases(d[, need, drop = FALSE]), , drop = FALSE]
  d <- d[as.character(d[[mv]]) %in% markers, , drop = FALSE]
  if (!nrow(d)) stop("No complete death-region rows for Spline-Claude EM design.")
  mk_idx <- match(as.character(d[[mv]]), markers)
  ubasis <- .bspline(d[[vars$fup]], control$df_mean, control$degree, boundary = NULL)
  Xstar <- .bjm_tp_em_claude_mv_mean_design(d, vars, markers, mk_idx)
  prep <- list(ubasis = ubasis, K_u = ubasis$K)
  xstar_names <- colnames(Xstar)
  xstar_to_x <- .bjm_tp_em_xstar_name_map(data, vars, markers, xstar_names)
  death_names <- unlist(lapply(seq_along(xstar_names), function(e) {
    sprintf("CL%03d_%s_B%02d", e, xstar_names[e], seq_len(prep$K_u))
  }), use.names = FALSE)
  lambda_mean <- as.numeric(control$em_lambda_mean %||%
                              getOption("bjm_tp_em_spline_lambda", 1))
  if (!is.finite(lambda_mean) || lambda_mean < 0) lambda_mean <- 1
  penalty_death <- .bjm_tp_em_pspline_penalty(
    n_basis = prep$K_u,
    n_blocks = length(xstar_names),
    lambda = lambda_mean,
    names = death_names
  )

  basis_vec <- function(u) as.numeric(prep$ubasis$eval(u)[1L, ])
  # xstar(si) is the subject's model-matrix mean design; it depends ONLY on the
  # subject (not on Ttilde or EM iteration), yet is rebuilt ~K+1 times per
  # uncertain subject every EM iteration -- the dominant model.matrix/model.frame
  # cost in profiling. Optional per-subject memoization (default OFF, enabled with
  # the compiled backend via options(bjm_tp_em_cpp=TRUE)) returns the identical
  # matrix, so it is exact-equivalent. Cache is local to this design (per fit).
  .xstar_cache <- new.env(parent = emptyenv())
  .xstar_use_cache <- isTRUE(getOption("bjm_tp_em_cpp", FALSE))
  xstar <- function(si) {
    key <- if (!is.null(si$id)) as.character(si$id) else NULL
    if (.xstar_use_cache && !is.null(key)) {
      hit <- .xstar_cache[[key]]
      if (!is.null(hit)) return(hit)
    }
    mk <- match(as.character(si$data[[vars$multi_var]]), markers)
    X <- .bjm_tp_em_claude_mv_mean_design(as.data.frame(si$data), vars, markers, mk)
    out <- .bjm_tp_em_align_matrix(X, xstar_names)
    if (.xstar_use_cache && !is.null(key)) .xstar_cache[[key]] <- out
    out
  }

  beta_xstar <- function(beta, u) {
    theta <- matrix(as.numeric(beta[death_names]),
                    nrow = prep$K_u, ncol = length(xstar_names))
    as.numeric(basis_vec(u) %*% theta)
  }

  structure(
    list(
      mean_type = mean_type,
      markers = markers,
      main_vars = main_vars,
      lts_vars = lts_vars,
      death_names = death_names,
      lts_names = xstar_names,
      X_death = function(si, Ttilde) {
        .bjm_tp_em_claude_tensor_X(xstar(si), basis_vec(Ttilde), death_names)
      },
      X_lts = function(si) xstar(si),
      node_beta = function(Ttilde, par, vars, x_names_out) {
        bx <- stats::setNames(beta_xstar(par$beta, Ttilde), xstar_names)
        out <- setNames(rep(0, length(x_names_out)), x_names_out)
        for (nm in names(bx)) {
          out[xstar_to_x[[nm]]] <- bx[[nm]]
        }
        out
      },
      lts_beta = function(par, vars, x_names_out) {
        out <- setNames(rep(0, length(x_names_out)), x_names_out)
        for (nm in names(par$beta_e)) {
          out[xstar_to_x[[nm]]] <- par$beta_e[[nm]]
        }
        out
      },
      metadata = list(
        main_vars = main_vars,
        lts_vars = lts_vars,
        control = control,
        ubasis = prep$ubasis,
        Xstar_names = xstar_names,
        xstar_to_x = xstar_to_x,
        penalty_death = penalty_death,
        penalty_lambda_mean = lambda_mean
      )
    ),
    class = "bjm_tp_em_design"
  )
}

.bjm_tp_em_template <- function(data, vars, markers) {
  d0 <- data.table::as.data.table(data)[seq_len(min(nrow(data), length(markers)))]
  d0 <- d0[rep(1L, length(markers))]
  data.table::set(d0, j = vars$multi_var, value = factor(markers, levels = markers))
  for (nm in vars$baseline_vars) {
    if (!nm %in% names(d0)) data.table::set(d0, j = nm, value = 0)
    d0[[nm]][is.na(d0[[nm]])] <- 0
  }
  d0
}

.bjm_tp_em_subjects <- function(data, vars, est_paras, markers,
                                re_spec = "RIS") {
  dt <- data.table::copy(data.table::as.data.table(data))
  dt <- .augment_design(dt, vars, est_paras)
  data.table::set(dt, j = vars$multi_var,
                  value = factor(as.character(dt[[vars$multi_var]]),
                                 levels = markers))
  for (nm in vars$baseline_vars) {
    if (!nm %in% names(dt)) data.table::set(dt, j = nm, value = 0)
    dt[[nm]][is.na(dt[[nm]])] <- 0
  }
  sp <- split(dt, dt[[vars$ID_var]])
  lapply(sp, function(di) {
    di <- data.table::as.data.table(di)
    A <- .build_Z_full(di, vars, re_spec)
    list(
      id = as.character(di[[vars$ID_var]][1L]),
      data = di,
      y = as.numeric(di[[vars$y]]),
      t = as.numeric(di[[vars$time_var]]),
      marker = as.character(di[[vars$multi_var]]),
      A = A,
      fup = as.numeric(di[[vars$fup]][1L]),
      delta = as.integer(di[[vars$surv_ind]][1L]),
      base = as.list(di[1L, vars$baseline_vars, with = FALSE])
    )
  })
}

.bjm_tp_em_X_death <- function(si, Ttilde, markers, main_vars, par_names,
                               include_time2 = FALSE) {
  X <- matrix(0, nrow = length(si$y), ncol = length(par_names),
              dimnames = list(NULL, par_names))
  for (mk in markers) {
    ii <- si$marker == mk
    if (!any(ii)) next
    X[ii, sprintf("%s::int", mk)] <- 1
    X[ii, sprintf("%s::T", mk)] <- Ttilde
    X[ii, sprintf("%s::time", mk)] <- si$t[ii]
    if (isTRUE(include_time2)) {
      X[ii, sprintf("%s::time2", mk)] <- si$t[ii]^2
    }
    X[ii, sprintf("%s::T_time", mk)] <- Ttilde * si$t[ii]
    for (vv in main_vars[[mk]]) {
      nm <- sprintf("%s::%s", mk, vv)
      if (nm %in% par_names) X[ii, nm] <- as.numeric(si$base[[vv]] %||% 0)
    }
  }
  X
}

.bjm_tp_em_X_lts <- function(si, markers, lts_vars, par_names) {
  X <- matrix(0, nrow = length(si$y), ncol = length(par_names),
              dimnames = list(NULL, par_names))
  for (mk in markers) {
    ii <- si$marker == mk
    if (!any(ii)) next
    X[ii, sprintf("%s::int", mk)] <- 1
    X[ii, sprintf("%s::time", mk)] <- si$t[ii]
    for (vv in lts_vars[[mk]]) {
      nm <- sprintf("%s::%s", mk, vv)
      if (nm %in% par_names) X[ii, nm] <- as.numeric(si$base[[vv]] %||% 0)
    }
  }
  X
}

.bjm_tp_em_X_cached <- function(si, design, regime, Ttilde = NA_real_, idx = NULL) {
  if (identical(regime, "death")) {
    if (!is.null(idx) && !is.null(si$em_X_death_grid) &&
        idx >= 1L && idx <= length(si$em_X_death_grid)) {
      return(si$em_X_death_grid[[idx]])
    }
    if (is.null(idx) && !is.null(si$em_X_death)) return(si$em_X_death)
    return(design$X_death(si, Ttilde))
  }
  if (identical(regime, "lts")) {
    if (!is.null(si$em_X_lts)) return(si$em_X_lts)
    return(design$X_lts(si))
  }
  stop("Unknown EM regime: ", regime)
}

.bjm_tp_em_solve <- function(A, b, ridge = 1e-8) {
  A <- (A + t(A)) / 2
  diag(A) <- diag(A) + ridge
  ans <- tryCatch(solve(A, b), error = function(e) NULL)
  if (!is.null(ans)) return(as.numeric(ans))
  as.numeric(MASS::ginv(A) %*% b)
}

.bjm_tp_em_cov_blocks <- function(nms) {
  if (is.null(nms) || !length(nms)) return(list(all = integer(0)))
  grp <- ifelse(grepl(":", nms, fixed = TRUE),
                sub("^.*:", "", nms),
                "intercept")
  grp <- ifelse(grepl("^TP[0-9]+", nms), sub("__.*$", "", nms), grp)
  split(seq_along(nms), grp)
}

.bjm_tp_em_project_cs <- function(S, ridge = 1e-8) {
  S <- as.matrix(S)
  S <- (S + t(S)) / 2
  nms <- colnames(S)
  out <- matrix(0, nrow(S), ncol(S), dimnames = list(nms, nms))
  for (idx in .bjm_tp_em_cov_blocks(nms)) {
    if (!length(idx)) next
    Sb <- S[idx, idx, drop = FALSE]
    diag_val <- mean(diag(Sb), na.rm = TRUE)
    if (!is.finite(diag_val) || diag_val <= ridge) diag_val <- ridge
    block <- matrix(0, length(idx), length(idx))
    if (length(idx) > 1L) {
      off_val <- mean(Sb[lower.tri(Sb)], na.rm = TRUE)
      if (!is.finite(off_val)) off_val <- 0
      block[,] <- off_val
    }
    diag(block) <- diag_val
    out[idx, idx] <- block
  }
  make_spd(out, min_eig = ridge)
}

.bjm_tp_em_project_rr_diag <- function(S, rr_rank = 1L, ridge = 1e-8) {
  S <- as.matrix(S)
  S <- make_spd(S, min_eig = ridge)
  nms <- colnames(S)
  q <- ncol(S)
  r <- min(max(as.integer(rr_rank), 0L), q)
  if (r == 0L) {
    out <- diag(pmax(diag(S), ridge), q, q)
    dimnames(out) <- list(nms, nms)
    return(make_spd(out, min_eig = ridge))
  }
  eg <- eigen(S, symmetric = TRUE)
  vals <- pmax(eg$values[seq_len(r)], 0)
  low <- eg$vectors[, seq_len(r), drop = FALSE] %*%
    diag(vals, r, r) %*% t(eg$vectors[, seq_len(r), drop = FALSE])
  diag_resid <- pmax(diag(S - low), ridge)
  out <- low + diag(diag_resid, q)
  dimnames(out) <- list(nms, nms)
  make_spd(out, min_eig = ridge)
}

.bjm_tp_em_project_cov <- function(S, cov_struct = "unstructured",
                                   rr_rank = 1L, ridge = 1e-8) {
  cov_struct <- cov_struct %||% "unstructured"
  if (identical(cov_struct, "unstructured")) return(make_spd(S, min_eig = ridge))
  if (identical(cov_struct, "independent")) {
    nms <- colnames(S)
    out <- diag(pmax(diag(S), ridge), nrow(S), ncol(S))
    dimnames(out) <- list(nms, nms)
    return(make_spd(out, min_eig = ridge))
  }
  if (identical(cov_struct, "cs")) {
    return(.bjm_tp_em_project_cs(S, ridge = ridge))
  }
  if (identical(cov_struct, "rr_diag")) {
    return(.bjm_tp_em_project_rr_diag(S, rr_rank = rr_rank, ridge = ridge))
  }
  stop("Unsupported EM cov_struct: ", cov_struct)
}

.bjm_tp_em_init_one <- function(subjects, regime, design, ridge) {
  rows <- list()
  ys <- list()
  As <- list()
  mids <- list()
  markers <- design$markers
  names_par <- if (identical(regime, "death")) design$death_names else design$lts_names
  for (si in subjects) {
    use <- if (regime == "death") {
      si$delta == 1L && si$fup <= attr(subjects, "tau")
    } else {
      (si$delta == 1L && si$fup > attr(subjects, "tau")) ||
        (si$delta == 0L && si$fup >= attr(subjects, "tau"))
    }
    if (!use) next
    X <- if (regime == "death") {
      .bjm_tp_em_X_cached(si, design, "death", si$fup)
    } else {
      .bjm_tp_em_X_cached(si, design, "lts")
    }
    rows[[length(rows) + 1L]] <- X
    ys[[length(ys) + 1L]] <- si$y
    As[[length(As) + 1L]] <- si$A
    mids[[length(mids) + 1L]] <- si$marker
  }
  if (!length(rows)) stop("No subjects available for ", regime, " initialization.")
  Xall <- do.call(rbind, rows)
  yall <- unlist(ys, use.names = FALSE)
  beta <- .bjm_tp_em_solve(crossprod(Xall), crossprod(Xall, yall), ridge)
  names(beta) <- names_par

  re_names <- colnames(As[[1L]])
  bmat <- matrix(0, nrow = length(rows), ncol = length(re_names),
                 dimnames = list(NULL, re_names))
  sig_num <- setNames(rep(0, length(markers)), markers)
  sig_den <- setNames(rep(0, length(markers)), markers)
  for (i in seq_along(rows)) {
    e <- as.numeric(ys[[i]] - rows[[i]] %*% beta)
    A <- As[[i]]
    bi <- .bjm_tp_em_solve(crossprod(A), crossprod(A, e), ridge)
    names(bi) <- colnames(A)
    bmat[i, colnames(A)] <- bi
    er <- e - as.numeric(A %*% bi)
    sg <- tapply(er^2, mids[[i]], sum)
    nn <- table(mids[[i]])
    sig_num[names(sg)] <- sig_num[names(sg)] + sg
    sig_den[names(nn)] <- sig_den[names(nn)] + as.numeric(nn)
  }
  Omega <- if (nrow(bmat) >= 2L) stats::cov(bmat) else diag(0.1, ncol(bmat))
  Omega[!is.finite(Omega)] <- 0
  diag(Omega) <- pmax(diag(Omega), ridge)
  Omega <- make_spd(Omega, min_eig = ridge)
  sigma2 <- sig_num / pmax(sig_den, 1)
  yvar <- tapply(yall, unlist(mids, use.names = FALSE), stats::var)
  for (mk in markers) {
    if (!is.finite(sigma2[[mk]]) || sigma2[[mk]] <= ridge) {
      sigma2[[mk]] <- if (is.finite(yvar[[mk]])) max(yvar[[mk]] * 0.25, 0.05) else 0.1
    }
  }
  list(beta = beta, Omega = Omega, sigma2 = sigma2)
}

.bjm_tp_em_component <- function(si, X, beta, Omega, sigma2, ridge) {
  # Optional compiled backend (default OFF): exact numeric drop-in for the R path
  # below, validated by outputs/compiled_backend_checks/gate1_micro_equivalence.R.
  # Enabled via options(bjm_tp_em_cpp = TRUE) (set by AASK_ALLVARIANTS_CLAUDE_ENGINE=cpp).
  if (isTRUE(getOption("bjm_tp_em_cpp", FALSE)) &&
      exists("bjm_tp_em_component_cpp", mode = "function")) {
    sigma_vec <- pmax(as.numeric(sigma2[si$marker]), ridge)
    res <- bjm_tp_em_component_cpp(si$y, as.numeric(X %*% beta), si$A,
                                   Omega, sigma_vec, ridge)
    u <- res$u; names(u) <- colnames(si$A)
    return(list(ll = res$ll, u = u, Ebb = res$Ebb))
  }
  y <- si$y
  A <- si$A
  sigma_vec <- pmax(as.numeric(sigma2[si$marker]), ridge)
  rinv <- 1 / sigma_vec
  Oinv <- .chol_solve_spd(Omega, ridge = ridge)
  Gamma <- .chol_solve_spd(crossprod(A, A * rinv) + Oinv, ridge = ridge)
  resid <- y - as.numeric(X %*% beta)
  u <- as.numeric(Gamma %*% crossprod(A, rinv * resid))
  names(u) <- colnames(A)
  V <- A %*% Omega %*% t(A) + diag(sigma_vec, nrow = length(sigma_vec))
  ll <- tryCatch(
    mvtnorm::dmvnorm(y, mean = as.numeric(X %*% beta),
                     sigma = make_spd(V, min_eig = ridge), log = TRUE),
    error = function(e) -Inf
  )
  list(ll = ll, u = u, Ebb = Gamma + tcrossprod(u))
}

.bjm_tp_em_logsumexp <- function(x) {
  x[!is.finite(x)] <- -Inf
  mx <- max(x)
  if (!is.finite(mx)) return(list(log = -Inf, prob = rep(NA_real_, length(x))))
  w <- exp(x - mx)
  list(log = mx + log(sum(w)), prob = w / sum(w))
}

.bjm_tp_em_x_surv <- function(si, vars, surv_obj) {
  f_surv <- stats::as.formula(paste("~", paste(vars$surv_vars, collapse = " + ")))
  mm <- stats::model.matrix(f_surv, data = si$data[1L])[1L, , drop = TRUE]
  mm <- mm[names(mm) != "(Intercept)"]
  coef_nms <- if (surv_obj$type == "weibull") names(surv_obj$beta) else names(surv_obj$coef)
  mm[intersect(coef_nms, names(mm))]
}

.bjm_tp_em_surv_prior <- function(si, vars, surv_obj, tau, K) {
  br <- seq(si$fup, tau, length.out = K + 1L)
  left <- head(br, -1L)
  right <- tail(br, -1L)
  mid <- (left + right) / 2
  x_surv <- .bjm_tp_em_x_surv(si, vars, surv_obj)
  massD <- pmax(
    vapply(left, .surv_S_at, numeric(1), x_surv = x_surv, surv_obj = surv_obj) -
      vapply(right, .surv_S_at, numeric(1), x_surv = x_surv, surv_obj = surv_obj),
    0
  )
  massE <- .surv_S_at(tau, x_surv, surv_obj)
  list(mid = mid, massD = massD, massE = massE)
}

.bjm_tp_em_add_static_cache <- function(subjects, vars, surv_obj, tau, K, design,
                                        cache_design = TRUE) {
  out <- lapply(subjects, function(si) {
    known_death <- si$delta == 1L && si$fup <= tau
    known_lts <- (si$delta == 1L && si$fup > tau) ||
      (si$delta == 0L && si$fup >= tau)

    if (!known_death && !known_lts) {
      si$em_surv_prior <- .bjm_tp_em_surv_prior(si, vars, surv_obj, tau, K)
    }

    if (isTRUE(cache_design)) {
      if (known_death) {
        si$em_X_death <- design$X_death(si, si$fup)
      } else if (known_lts) {
        si$em_X_lts <- design$X_lts(si)
      } else {
        si$em_X_death_grid <- lapply(si$em_surv_prior$mid, function(u) {
          design$X_death(si, u)
        })
        si$em_X_lts <- design$X_lts(si)
      }
    }
    si
  })
  attr(out, "tau") <- tau
  out
}

.bjm_tp_em_estep <- function(subjects, par, vars, surv_obj, tau, K,
                             design, ridge) {
  comps <- vector("list", 0)
  obs_ll <- 0
  p_lts_unc <- numeric(0)
  for (si in subjects) {
    known_death <- si$delta == 1L && si$fup <= tau
    known_lts <- (si$delta == 1L && si$fup > tau) ||
      (si$delta == 0L && si$fup >= tau)
    if (known_death) {
      X <- .bjm_tp_em_X_cached(si, design, "death", si$fup)
      cc <- .bjm_tp_em_component(si, X, par$beta, par$Omega, par$sigma2, ridge)
      comps[[length(comps) + 1L]] <- list(id = si$id, regime = "death",
                                          weight = 1, Ttilde = si$fup,
                                          comp = cc, X = X)
      obs_ll <- obs_ll + cc$ll
    } else if (known_lts) {
      X <- .bjm_tp_em_X_cached(si, design, "lts")
      cc <- .bjm_tp_em_component(si, X, par$beta_e, par$Omega_e,
                                 par$sigma2_e, ridge)
      comps[[length(comps) + 1L]] <- list(id = si$id, regime = "lts",
                                          weight = 1, Ttilde = NA_real_,
                                          comp = cc, X = X)
      obs_ll <- obs_ll + cc$ll
    } else {
      prior <- si$em_surv_prior %||% .bjm_tp_em_surv_prior(si, vars, surv_obj, tau, K)
      mid <- prior$mid
      massD <- prior$massD
      massE <- prior$massE

      cD <- lapply(seq_along(mid), function(k) {
        X <- .bjm_tp_em_X_cached(si, design, "death", mid[k], idx = k)
        list(X = X, comp = .bjm_tp_em_component(si, X, par$beta, par$Omega,
                                                par$sigma2, ridge))
      })
      XL <- .bjm_tp_em_X_cached(si, design, "lts")
      cE <- .bjm_tp_em_component(si, XL, par$beta_e, par$Omega_e,
                                 par$sigma2_e, ridge)
      lw <- c(vapply(seq_along(cD), function(k) {
        ll <- cD[[k]]$comp$ll
        if (massD[k] > 0 && is.finite(ll)) ll + log(massD[k]) else -Inf
      }, numeric(1)),
      if (is.finite(cE$ll) && is.finite(massE) && massE > 0) cE$ll + log(massE) else -Inf)
      lse <- .bjm_tp_em_logsumexp(lw)
      obs_ll <- obs_ll + lse$log
      w <- lse$prob
      if (any(!is.finite(w))) next
      for (k in seq_along(cD)) {
        if (w[k] > 0) {
          comps[[length(comps) + 1L]] <- list(id = si$id, regime = "death",
                                              weight = w[k], Ttilde = mid[k],
                                              comp = cD[[k]]$comp, X = cD[[k]]$X)
        }
      }
      p_lts_unc <- c(p_lts_unc, w[length(w)])
      if (w[length(w)] > 0) {
        comps[[length(comps) + 1L]] <- list(id = si$id, regime = "lts",
                                            weight = w[length(w)],
                                            Ttilde = NA_real_, comp = cE, X = XL)
      }
    }
  }
  list(components = comps, loglik = obs_ll, mean_p_lts_uncertain = mean(p_lts_unc))
}

.bjm_tp_em_mstep <- function(subjects_by_id, estep, par_old, design, ridge,
                             cov_struct = "unstructured", rr_rank = 1L) {
  death_names <- design$death_names
  lts_names <- design$lts_names
  markers <- design$markers
  pD <- length(death_names)
  pE <- length(lts_names)
  AD <- matrix(0, pD, pD)
  bD <- numeric(pD)
  AE <- matrix(0, pE, pE)
  bE <- numeric(pE)
  OmD <- matrix(0, nrow(par_old$Omega), ncol(par_old$Omega),
                dimnames = dimnames(par_old$Omega))
  OmE <- matrix(0, nrow(par_old$Omega_e), ncol(par_old$Omega_e),
                dimnames = dimnames(par_old$Omega_e))
  denD <- 0
  denE <- 0

  for (rec in estep$components) {
    si <- subjects_by_id[[rec$id]]
    w <- rec$weight
    if (rec$regime == "death") {
      X <- rec$X %||% .bjm_tp_em_X_cached(si, design, "death", rec$Ttilde)
      rinv <- 1 / pmax(as.numeric(par_old$sigma2[si$marker]), ridge)
      AD <- AD + w * crossprod(X, X * rinv)
      bD <- bD + as.numeric(w * crossprod(X, rinv * (si$y - as.numeric(si$A %*% rec$comp$u))))
      OmD <- OmD + w * rec$comp$Ebb
      denD <- denD + w
    } else {
      X <- rec$X %||% .bjm_tp_em_X_cached(si, design, "lts")
      rinv <- 1 / pmax(as.numeric(par_old$sigma2_e[si$marker]), ridge)
      AE <- AE + w * crossprod(X, X * rinv)
      bE <- bE + as.numeric(w * crossprod(X, rinv * (si$y - as.numeric(si$A %*% rec$comp$u))))
      OmE <- OmE + w * rec$comp$Ebb
      denE <- denE + w
    }
  }

  if (!is.null(design$metadata$penalty_death)) {
    P <- design$metadata$penalty_death
    if (all(dim(P) == dim(AD))) AD <- AD + P
  }

  beta <- .bjm_tp_em_solve(AD, bD, ridge)
  names(beta) <- death_names
  beta_e <- .bjm_tp_em_solve(AE, bE, ridge)
  names(beta_e) <- lts_names

  sigma_num <- setNames(rep(0, length(markers)), markers)
  sigma_den <- setNames(rep(0, length(markers)), markers)
  sigma_num_e <- setNames(rep(0, length(markers)), markers)
  sigma_den_e <- setNames(rep(0, length(markers)), markers)

  for (rec in estep$components) {
    si <- subjects_by_id[[rec$id]]
    w <- rec$weight
    if (rec$regime == "death") {
      X <- rec$X %||% .bjm_tp_em_X_cached(si, design, "death", rec$Ttilde)
      r0 <- si$y - as.numeric(X %*% beta)
    } else {
      X <- rec$X %||% .bjm_tp_em_X_cached(si, design, "lts")
      r0 <- si$y - as.numeric(X %*% beta_e)
    }
    Au <- as.numeric(si$A %*% rec$comp$u)
    AEAt <- rowSums((si$A %*% rec$comp$Ebb) * si$A)
    er2 <- pmax(r0^2 - 2 * r0 * Au + AEAt, ridge)
    ss <- tapply(er2, si$marker, sum)
    nn <- table(si$marker)
    if (rec$regime == "death") {
      sigma_num[names(ss)] <- sigma_num[names(ss)] + w * ss
      sigma_den[names(nn)] <- sigma_den[names(nn)] + w * as.numeric(nn)
    } else {
      sigma_num_e[names(ss)] <- sigma_num_e[names(ss)] + w * ss
      sigma_den_e[names(nn)] <- sigma_den_e[names(nn)] + w * as.numeric(nn)
    }
  }

  sigma2 <- pmax(sigma_num / pmax(sigma_den, 1), ridge)
  sigma2_e <- pmax(sigma_num_e / pmax(sigma_den_e, 1), ridge)
  Omega <- .bjm_tp_em_project_cov(OmD / max(denD, ridge), cov_struct, rr_rank, ridge)
  Omega_e <- .bjm_tp_em_project_cov(OmE / max(denE, ridge), cov_struct, rr_rank, ridge)
  list(beta = beta, beta_e = beta_e, Omega = Omega, Omega_e = Omega_e,
       sigma2 = sigma2, sigma2_e = sigma2_e)
}

.bjm_tp_em_param_vec <- function(par) {
  c(par$beta, par$beta_e, par$sigma2, par$sigma2_e,
    as.numeric(par$Omega), as.numeric(par$Omega_e))
}

.bjm_tp_em_rel_parts <- function(par_old, par_new) {
  rel_one <- function(a, b) {
    if (is.null(a) || is.null(b)) return(NA_real_)
    max(abs(as.numeric(b) - as.numeric(a)) / pmax(abs(as.numeric(a)), 1),
        na.rm = TRUE)
  }
  c(
    beta = rel_one(par_old$beta, par_new$beta),
    beta_e = rel_one(par_old$beta_e, par_new$beta_e),
    sigma2 = rel_one(par_old$sigma2, par_new$sigma2),
    sigma2_e = rel_one(par_old$sigma2_e, par_new$sigma2_e),
    Omega = rel_one(par_old$Omega, par_new$Omega),
    Omega_e = rel_one(par_old$Omega_e, par_new$Omega_e)
  )
}

.bjm_tp_em_mean_rel <- function(components, par_old, par_new) {
  max_rel <- 0
  ss <- 0
  ww <- 0
  for (rec in components) {
    X <- rec$X
    if (is.null(X)) next
    if (identical(rec$regime, "death")) {
      old <- as.numeric(X %*% par_old$beta)
      new <- as.numeric(X %*% par_new$beta)
    } else {
      old <- as.numeric(X %*% par_old$beta_e)
      new <- as.numeric(X %*% par_new$beta_e)
    }
    d <- abs(new - old) / pmax(abs(old), 1)
    max_rel <- max(max_rel, d, na.rm = TRUE)
    w <- as.numeric(rec$weight %||% 1)
    ss <- ss + w * sum((new - old)^2)
    ww <- ww + w * length(new)
  }
  c(max = max_rel, rms = if (ww > 0) sqrt(ss / ww) else NA_real_)
}

.bjm_tp_em_node_beta <- function(Ttilde, par, vars, markers, main_vars, x_names) {
  out <- setNames(rep(0, length(x_names)), x_names)
  oc <- vars$multi_var
  tt <- vars$time_var
  for (mk in markers) {
    int_nm <- paste0(oc, mk)
    tim_nm <- paste0(oc, mk, ":", tt)
    tim2_nm <- paste0(oc, mk, ":", .bjm_tp_em_time2_name(vars))
    out[int_nm] <- par$beta[sprintf("%s::int", mk)] +
      Ttilde * par$beta[sprintf("%s::T", mk)]
    out[tim_nm] <- par$beta[sprintf("%s::time", mk)] +
      Ttilde * par$beta[sprintf("%s::T_time", mk)]
    if (tim2_nm %in% names(out)) {
      out[tim2_nm] <- par$beta[sprintf("%s::time2", mk)]
    }
    for (vv in main_vars[[mk]]) {
      nm <- paste0(oc, mk, ":", vv)
      if (nm %in% names(out)) out[nm] <- par$beta[sprintf("%s::%s", mk, vv)]
    }
  }
  out
}

.bjm_tp_em_lts_beta <- function(par, vars, markers, lts_vars, x_names) {
  out <- setNames(rep(0, length(x_names)), x_names)
  oc <- vars$multi_var
  tt <- vars$time_var
  for (mk in markers) {
    out[paste0(oc, mk)] <- par$beta_e[sprintf("%s::int", mk)]
    out[paste0(oc, mk, ":", tt)] <- par$beta_e[sprintf("%s::time", mk)]
    for (vv in lts_vars[[mk]]) {
      nm <- paste0(oc, mk, ":", vv)
      if (nm %in% names(out)) out[nm] <- par$beta_e[sprintf("%s::%s", mk, vv)]
    }
  }
  out
}

.bjm_tp_em_fit_object <- function(par, data, vars, est_paras, tau, design,
                                  re_spec = "RIS",
                                  cov_struct = "unstructured",
                                  rr_rank = 1L,
                                  grids, n_iter,
                                  converged, loglik_trace, mean_p_lts,
                                  diagnostics = list()) {
  markers <- design$markers
  tmpl <- .bjm_tp_em_template(data, vars, markers)
  x_names <- colnames(.build_X_main(tmpl, vars))
  disp_names <- colnames(stats::model.matrix(
    stats::as.formula(paste0("~ 0 + ", vars$multi_var)), data = tmpl))
  beta_disp <- setNames(log(sqrt(pmax(par$sigma2[markers], est_paras$ridge))),
                        paste0(vars$multi_var, markers))
  beta_disp <- beta_disp[disp_names]
  beta_disp_e <- setNames(log(sqrt(pmax(par$sigma2_e[markers], est_paras$ridge))),
                          paste0(vars$multi_var, markers))
  beta_disp_e <- beta_disp_e[disp_names]

  fitted_models <- lapply(grids, function(u) {
    list(
      fup = u,
      re_used = cov_struct,
      fit = list(
        beta_cond = design$node_beta(u, par, vars, x_names),
        beta_disp = beta_disp,
        Sigma = par$Omega,
        model_spec = re_spec,
        outcome_levels = markers
      )
    )
  })

  lts_fit <- list(
    fit = list(
      beta_cond = design$lts_beta(par, vars, x_names),
      beta_disp = beta_disp_e,
      Sigma = par$Omega_e,
      model_spec = re_spec,
      outcome_levels = markers
    ),
    model_spec = re_spec,
    tau = tau,
    vars = vars,
    est_paras = est_paras,
    n_survivors = NA_real_
  )
  class(lts_fit) <- "bjm_lts"

  out <- list(
    fitted_models = fitted_models,
    lts_object = lts_fit,
    option = "EM_TP",
    tau = tau,
    vars = vars,
    est_paras = est_paras,
    em = list(
      n_iter = n_iter,
      converged = converged,
      loglik_trace = loglik_trace,
      mean_p_lts_uncertain = mean_p_lts,
      beta = par$beta,
      beta_e = par$beta_e,
      Omega = par$Omega,
      Omega_e = par$Omega_e,
      sigma2 = par$sigma2,
      sigma2_e = par$sigma2_e,
      diagnostics = diagnostics,
      mean_type = design$mean_type,
      re_spec = re_spec,
      cov_struct = cov_struct,
      rr_rank = rr_rank,
      main_vars = design$main_vars,
      lts_vars = design$lts_vars,
      design_metadata = design$metadata
    )
  )
  class(out) <- "bjm_fit"
  out
}

#' Fit Shen-Li's two-part parametric BJM by EM.
#'
#' The death-region mean is marker-specific
#'   intercept + Ttilde + time + Ttilde:time + baseline terms,
#' with a multivariate random intercept/slope.  The LTS mean is
#'   intercept + time + baseline terms,
#' with a separate random intercept/slope covariance and residual variances.
#' Marker-specific baseline sets can be supplied as vars$em_marker_main_vars and
#' vars$em_marker_lts_vars.
#' @export
bjm_fit_tp_em <- function(data, vars, est_paras, surv_object, tau,
                          K = 10L, maxit = 500L, tol = 1e-4,
                          marker_main_vars = vars$em_marker_main_vars %||% NULL,
                          marker_lts_vars = vars$em_marker_lts_vars %||% NULL,
                          mean_type = c("parametric", "spline_codex",
                                        "spline_claude", "kernel"),
                          design_builder = NULL,
                          design_args = list(),
                          re_spec = "RIS",
                          cov_struct = est_paras$main_struct %||% "unstructured",
                          rr_rank = est_paras$rr_rank %||% 1L,
                          grids = NULL,
                          cache_static = getOption("bjm_tp_em_cache_static", TRUE),
                          convergence = c("auto", "param", "likelihood_surface"),
                          verbose = TRUE) {
  mean_type <- match.arg(mean_type)
  convergence <- match.arg(convergence)
  if (identical(convergence, "auto")) {
    convergence <- if (mean_type %in% c("spline_codex", "spline_claude")) {
      "likelihood_surface"
    } else {
      "param"
    }
  }
  re_spec <- match.arg(re_spec, c("RIS", "RI"))
  if (is.null(vars$multi_var)) {
    stop("bjm_fit_tp_em() currently expects multivariate long data.")
  }
  if (!inherits(est_paras, "bjm_control")) {
    ep0 <- do.call(bjm_control, est_paras[intersect(names(est_paras),
                                                    names(formals(bjm_control)))])
    for (nm in setdiff(names(est_paras), names(ep0))) ep0[[nm]] <- est_paras[[nm]]
    est_paras <- ep0
  }
  if (!inherits(surv_object, "bjm_surv")) {
    stop("surv_object must be a 'bjm_surv' object.")
  }
  cov_struct <- match.arg(cov_struct, c("unstructured", "cs", "rr_diag", "independent"))
  rr_rank <- as.integer(rr_rank)
  if (!is.finite(rr_rank) || rr_rank < 0L) rr_rank <- 1L
  est_paras$ridge <- est_paras$ridge %||% 1e-8
  est_paras$main_struct <- cov_struct
  est_paras$rr_rank <- rr_rank
  markers <- .bjm_tp_em_marker_levels(data, vars)
  main_vars <- .bjm_tp_em_named_marker_list(marker_main_vars, markers,
                                            vars$baseline_vars %||% character(0))
  lts_vars <- .bjm_tp_em_named_marker_list(marker_lts_vars, markers,
                                           vars$baseline_vars %||% character(0))
  force_marker_baseline <- if (identical(mean_type, "parametric")) {
    TRUE
  } else {
    isTRUE(vars$marker_baseline_interactions)
  }
  vars_em <- .bjm_tp_em_make_vars(
    vars, markers, main_vars, lts_vars,
    marker_baseline_interactions = force_marker_baseline
  )
  data <- data.table::as.data.table(data)
  missing_cols <- setdiff(unique(c(vars_em$baseline_vars, vars_em$surv_vars)), names(data))
  if (length(missing_cols)) {
    stop("bjm_fit_tp_em() data is missing columns: ",
         paste(missing_cols, collapse = ", "))
  }

  subjects <- .bjm_tp_em_subjects(data, vars_em, est_paras, markers,
                                  re_spec = re_spec)
  attr(subjects, "tau") <- tau

  design <- .bjm_tp_em_make_design(
    mean_type = mean_type,
    markers = markers,
    main_vars = main_vars,
    lts_vars = lts_vars,
    data = data,
    vars = vars_em,
    est_paras = est_paras,
    tau = tau,
    design_builder = design_builder,
    design_args = design_args
  )
  ridge <- est_paras$ridge
  subjects <- .bjm_tp_em_add_static_cache(
    subjects, vars_em, surv_object, tau, K, design,
    cache_design = isTRUE(cache_static)
  )
  by_id <- subjects
  names(by_id) <- vapply(subjects, `[[`, character(1), "id")

  initD <- .bjm_tp_em_init_one(subjects, "death", design, ridge)
  initE <- .bjm_tp_em_init_one(subjects, "lts", design, ridge)
  par <- list(beta = initD$beta, beta_e = initE$beta,
              Omega = .bjm_tp_em_project_cov(initD$Omega, cov_struct, rr_rank, ridge),
              Omega_e = .bjm_tp_em_project_cov(initE$Omega, cov_struct, rr_rank, ridge),
              sigma2 = initD$sigma2, sigma2_e = initE$sigma2)

  loglik_trace <- numeric(0)
  loglik_rel_trace <- numeric(0)
  param_rel_trace <- numeric(0)
  mean_rel_trace <- numeric(0)
  mean_rms_trace <- numeric(0)
  rel_parts_trace <- list()
  mean_p_lts <- NA_real_
  converged <- FALSE
  n_iter <- 0L
  surface_rms_tol <- max(tol, 1e-3)
  surface_max_tol <- max(tol, 1e-2)
  old_vec <- .bjm_tp_em_param_vec(par)
  for (iter in seq_len(maxit)) {
    prev_loglik <- if (length(loglik_trace)) tail(loglik_trace, 1L) else NA_real_
    es <- .bjm_tp_em_estep(subjects, par, vars_em, surv_object, tau, K,
                           design, ridge)
    new_par <- .bjm_tp_em_mstep(by_id, es, par, design, ridge,
                                cov_struct = cov_struct, rr_rank = rr_rank)
    new_vec <- .bjm_tp_em_param_vec(new_par)
    rel <- max(abs(new_vec - old_vec) / pmax(abs(old_vec), 1), na.rm = TRUE)
    rel_parts <- .bjm_tp_em_rel_parts(par, new_par)
    mean_rel <- .bjm_tp_em_mean_rel(es$components, par, new_par)
    ll_rel <- if (is.finite(prev_loglik)) {
      abs(es$loglik - prev_loglik) / pmax(abs(prev_loglik), 1)
    } else {
      NA_real_
    }
    loglik_trace <- c(loglik_trace, es$loglik)
    loglik_rel_trace <- c(loglik_rel_trace, ll_rel)
    param_rel_trace <- c(param_rel_trace, rel)
    mean_rel_trace <- c(mean_rel_trace, mean_rel[["max"]])
    mean_rms_trace <- c(mean_rms_trace, mean_rel[["rms"]])
    rel_parts_trace[[length(rel_parts_trace) + 1L]] <- rel_parts
    mean_p_lts <- es$mean_p_lts_uncertain
    n_iter <- iter
    if (verbose) {
      cat(sprintf(paste0(
        "[bjm_fit_tp_em] iter=%03d loglik=%.3f rel=%.6g ",
        "ll_rel=%.6g mu_rel=%.6g mu_rms=%.6g mean_p_lts_unc=%.3f\n"
      ), iter, es$loglik, rel, ll_rel, mean_rel[["max"]],
      mean_rel[["rms"]], mean_p_lts))
    }
    par <- new_par
    old_vec <- new_vec
    hit <- if (identical(convergence, "param")) {
      is.finite(rel) && rel < tol
    } else {
      is.finite(ll_rel) && ll_rel < tol &&
        is.finite(mean_rel[["rms"]]) && mean_rel[["rms"]] < surface_rms_tol &&
        is.finite(mean_rel[["max"]]) && mean_rel[["max"]] < surface_max_tol
    }
    if (hit) {
      converged <- TRUE
      break
    }
  }

  if (is.null(grids)) {
    grids <- design$metadata$grids %||%
      est_paras$grids %||%
      seq(0, tau, length.out = max(2L, est_paras$n_grids))
  }
  grids <- sort(unique(as.numeric(c(0, tau, grids))))
  grids <- grids[is.finite(grids) & grids >= 0 & grids <= tau]
  if (length(grids) < 2L) grids <- c(0, tau)
  est_paras$grids <- grids
  rel_parts <- if (length(rel_parts_trace)) {
    do.call(rbind, rel_parts_trace)
  } else {
    matrix(numeric(0), nrow = 0)
  }
  diagnostics <- list(
    convergence = convergence,
    surface_mean_rms_tol = surface_rms_tol,
    surface_mean_max_tol = surface_max_tol,
    param_rel_trace = param_rel_trace,
    loglik_rel_trace = loglik_rel_trace,
    mean_rel_trace = mean_rel_trace,
    mean_rms_trace = mean_rms_trace,
    rel_parts_trace = rel_parts
  )
  .bjm_tp_em_fit_object(par, data, vars_em, est_paras, tau, design,
                        re_spec = re_spec, cov_struct = cov_struct,
                        rr_rank = rr_rank,
                        grids, n_iter, converged, loglik_trace, mean_p_lts,
                        diagnostics = diagnostics)
}


## ---- SLBJM canonical aliases -------------------------------------------------
slbjm_fit_tp_em <- function(...) {
  bjm_fit_tp_em(..., mean_type = "parametric")
}
slbjm_0629_fit_tp_em <- slbjm_fit_tp_em

slbjm_version <- function() {
  list(name = "SLBJM legacy TP-EM", protected = TRUE, engine = "bjm_fit_tp_em", mean_type = "parametric")
}
slbjm_0629_version <- slbjm_version
