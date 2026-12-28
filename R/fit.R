#' Fit a semiparametric backward joint model
#'
#' @param data An `sbjm_data` object from [sbjm_prepare()].
#' @param tau Long-term-survivor threshold in the same units as event time.
#'   Required when `lts = TRUE`; must be `NULL` when `lts = FALSE`.
#' @param random Random intercept (`"RI"`) or random intercept and slope
#'   (`"RIS"`) for every marker.
#' @param covariance Random-effect covariance family: heterogeneous compound
#'   symmetry (`"HCS"`), diagonal (`"IND"`), unstructured (`"UN"`), or
#'   reduced-rank plus diagonal (`"RR_DIAG"`).
#' @param sharing Whether the finite and long-term-survivor regimes share
#'   covariance parameters.
#' @param covariance_time `"constant"` or `"log-linear"`. Log-linear fits
#'   one random-effect log-variance slope per marker and the residual variance
#'   trends against the original, uncentered, unscaled event time. Every
#'   marker's slope is shared by its random intercept and slope, so all
#'   random-effect correlations remain constant. For numerical safety, trend
#'   slopes are searched within `+/-600 / max(abs(event_time, tau))`, in the
#'   inverse of the supplied event-time unit; event times are not transformed.
#' @param residual Marker-specific (`"marker"`) or common residual variance.
#' @param rank Rank for `covariance = "RR_DIAG"`.
#' @param df Number of event-time spline basis functions.
#' @param n_int Number of quadrature intervals for a censored finite event time.
#' @param lambda Initial or fixed smoothing parameters. With
#'   `smoothing_scope = "pooled"`, supply a named vector containing
#'   `intercept`, `time`, and `baseline`. With `smoothing_scope = "marker"`,
#'   either supply that vector to initialize every marker equally or a numeric
#'   marker-by-3 matrix whose row names match `data$markers` and whose columns
#'   are `intercept`, `time`, and `baseline`. A named marker-specific vector
#'   returned in `fit$lambda` can also be reused directly.
#' @param smoothing Fellner--Schall (`"hfs"`) or fixed smoothing parameters.
#' @param smoothing_scope Pool each smoothing parameter over outcomes
#'   (`"pooled"`) or estimate/use separate intercept, measurement-time, and
#'   baseline smoothing parameters for every marker (`"marker"`). Within a
#'   marker, the baseline smoothing parameter is shared across its baseline
#'   covariate curves.
#' @param maxit,tol,hfs_maxit,verbose Numerical controls passed to the validated
#'   fitting engine.
#' @param lts Include a separate long-term-survivor component (default `TRUE`).
#'   `FALSE` fits a single longitudinal model over all finite event times.
#' @param survival_model `NULL` resolves to the legacy `"cox"` model with LTS.
#'   No-LTS fitting requires explicit `"weibull"`: a common-shape Weibull
#'   regression estimated from one positive observed event/censoring record
#'   per subject. Survival estimates are fixed during longitudinal fitting.
#' @param basis_boundary Optional increasing finite spline boundary. The LTS
#'   default is the legacy support range. The no-LTS default is
#'   `c(0, max(observed follow-up))`; it is independent of quadrature order.
#' @param mean_extrapolation `NULL` resolves to legacy `"clamp"` with LTS and
#'   derivative-matched `"linear"` continuation without LTS. Other combinations
#'   are unsupported. No-LTS continuation introduces no extra coefficients.
#' @param quad_order No-LTS Gauss--Legendre order, an integer from 4 to 1024,
#'   default 64. An explicit `n_int` is rejected without LTS; an explicit
#'   `quad_order` is rejected with LTS. New fits use the fixed probability map
#'   `q = 1 - (1-r)^4` and its positive Jacobian weights. The rule and power are
#'   recorded; they add no model parameters or density evaluations per order.
#'
#' @details No-LTS fitting relies on parametric survival-tail and longitudinal
#'   extrapolation assumptions. It is not nonparametric identification of the
#'   unobserved tail. In particular, linear continuation need not reproduce a
#'   cubic generating curve beyond the chosen boundary. Log-linear variance
#'   trends use actual event times, with numerical slope bounds based on the
#'   stored spline boundary rather than the quadrature grid. Invalid components
#'   fail explicitly. Full-support quadrature approximates the infinite
#'   integral; it does not impose a finite event-time cutoff.
#'   Positive weights that round to a finite interval endpoint evaluate the
#'   continuous density at that endpoint; their count is recorded. Intervals
#'   narrower than eight machine epsilons times their time scale fail explicitly.
#'   Transformed weight sums must agree with one within `1e-12` before roundoff
#'   correction. This numerical rule was selected from development comparisons
#'   with independent integration, not from coverage outcomes.
#'
#'   Without LTS, `fit$loglik` and the iteration traces omit the fixed survival
#'   contribution and use longitudinal likelihood conditional on the observed
#'   event/censoring record. `fit$loglik_joint` adds the fitted survival density
#'   for events and survival probability for censoring exactly once.
#'   This is the likelihood on the prepared longitudinal response scale;
#'   it excludes the independent censoring law and response-transformation Jacobians.
#'   `support$nodes[[i]]$p` are conditional weights; `support$log_mass[i]`
#'   stores the censoring survival mass on the log scale to avoid underflow.
#'
#'   A fixed-parameter Q-versus-2Q check uses a maximum subject-level relative
#'   integral difference of `1e-6`. Failure sets `fit$quadrature_ok = FALSE`
#'   and prevents numerical qualification without changing optimizer convergence.
#'   Refinement agreement is not an error bound; concentrated integrands require
#'   independent integration checks. Subject bootstrap must repeat preparation,
#'   survival fitting, boundary construction, and longitudinal fitting. The
#'   normal-equation inverse alone is not a bootstrap standard error.
#'   `max_relative_refinement_difference` describes Q-versus-2Q agreement, not
#'   a guaranteed integration-error bound. Older no-LTS development objects with
#'   no recorded power retain the original power-1 prediction rule.
#'
#' @return A `spline_bjm` model. `baseline_labels` maps safe internal design
#'   names to the corresponding user-facing model-matrix columns. In `fit`,
#'   `loglik_path` and `iterations` cover committed fixed-smoothing cycles;
#'   `attempted_iterations` also counts a rolled-back candidate cycle;
#'   `lambda_trace` is the complete HFS proposal history; and
#'   `hfs_stop_reason` records why smoothing stopped. The fields
#'   `Omega_lts_evaluated`, `sb_lts_evaluated`, and
#'   `residual_variance_lts_evaluated` report the covariance actually used at
#'   the tail threshold; the corresponding fields without `_evaluated` retain
#'   the base parameters.
#' @export
sbjm_fit <- function(
    data, tau = NULL, random = c("RI", "RIS"),
    covariance = c("HCS", "IND", "UN", "RR_DIAG"),
    sharing = c("shared", "separate"),
    covariance_time = c("constant", "log-linear"),
    residual = c("marker", "common"), rank = 1L, df = 5L, n_int = 8L,
    lambda = c(intercept = 10, time = 10, baseline = 10),
    smoothing = c("hfs", "fixed"),
    smoothing_scope = c("pooled", "marker"), maxit = 80L, tol = 1e-4,
    hfs_maxit = 60L, verbose = FALSE, lts = TRUE,
    survival_model = NULL, basis_boundary = NULL,
    mean_extrapolation = NULL, quad_order = 64L) {
  if (!inherits(data, "sbjm_data")) {
    stop("data must come from sbjm_prepare().", call. = FALSE)
  }
  if (!is.logical(lts) || length(lts) != 1L || is.na(lts))
    stop("lts must be TRUE or FALSE.", call. = FALSE)
  if (lts) {
    if (is.null(survival_model)) survival_model <- "cox"
    if (!identical(survival_model, "cox"))
      stop("LTS mode currently requires survival_model = 'cox'.", call. = FALSE)
    if (!missing(quad_order))
      stop("quad_order is for no-LTS mode; use n_int with LTS.", call. = FALSE)
    if (!is.null(mean_extrapolation) && !identical(mean_extrapolation, "clamp"))
      stop("LTS mode retains the legacy clamped spline basis.", call. = FALSE)
    mean_extrapolation <- "clamp"
  } else {
    if (!is.null(tau)) stop("lts = FALSE requires tau = NULL.", call. = FALSE)
    if (!identical(survival_model, "weibull"))
      stop("lts = FALSE requires explicit survival_model = 'weibull'.", call. = FALSE)
    if (!missing(n_int)) stop("use quad_order instead of n_int with lts = FALSE.", call. = FALSE)
    if (is.null(mean_extrapolation)) mean_extrapolation <- "linear"
    if (!identical(mean_extrapolation, "linear"))
      stop("no-LTS mode requires mean_extrapolation = 'linear'.", call. = FALSE)
    quad_order <- .sbjm_quad_order(quad_order)
  }
  random <- match.arg(toupper(random), c("RI", "RIS"))
  covariance <- match.arg(
    toupper(covariance),
    c("HCS", "IND", "UN", "RR_DIAG")
  )
  sharing <- toupper(match.arg(tolower(sharing), c("shared", "separate")))
  if (!lts && sharing != "SHARED")
    stop("sharing = 'separate' requires an LTS regime.", call. = FALSE)
  covariance_time <- match.arg(tolower(covariance_time),
                               c("constant", "log-linear"))
  residual <- match.arg(tolower(residual), c("marker", "common"))
  smoothing <- match.arg(tolower(smoothing), c("hfs", "fixed"))
  smoothing_scope <- match.arg(
    tolower(smoothing_scope), c("pooled", "marker")
  )
  lambda <- .sbjm_normalize_lambda(
    lambda, data$markers, smoothing_scope, smoothing
  )
  integer_control <- c(df = df, n_int = n_int, maxit = maxit,
                       hfs_maxit = hfs_maxit)
  if (!is.numeric(integer_control) || any(!is.finite(integer_control)) ||
      any(integer_control != as.integer(integer_control)) ||
      df < 4L || any(integer_control[c("n_int", "maxit", "hfs_maxit")] < 1L)) {
    stop("df must be an integer >= 4; n_int, maxit, and hfs_maxit must be ",
         "positive integers.", call. = FALSE)
  }
  if (!is.numeric(tol) || length(tol) != 1L || !is.finite(tol) || tol <= 0 ||
      length(verbose) != 1L || !is.logical(verbose) || is.na(verbose)) {
    stop("tol must be positive and verbose must be TRUE or FALSE.",
         call. = FALSE)
  }
  if (covariance == "RR_DIAG" &&
      (!is.numeric(rank) || length(rank) != 1L || !is.finite(rank) ||
       rank != as.integer(rank) ||
       rank < 1L)) {
    stop("rank must be one positive integer for RR_DIAG.", call. = FALSE)
  }
  df <- as.integer(df); n_int <- as.integer(n_int)
  maxit <- as.integer(maxit); hfs_maxit <- as.integer(hfs_maxit)
  omega <- list(family = covariance, sharing = sharing)
  residual_spec <- list(
    family = if (residual == "marker") "MARKER_DIAG" else "COMMON",
    sharing = sharing
  )
  if (covariance == "RR_DIAG") omega$rank <- as.integer(rank)
  if (covariance_time == "log-linear") {
    # Both trends use raw Ttilde. The engine rejects center/scale fields.
    omega$trend <- list(slope = rep(0, length(data$markers)))
    residual_spec$trend <- list(slope = rep(
      0, if (residual == "marker") length(data$markers) else 1L
    ))
  }
  long <- data$data
  ids <- unique(as.character(long$subject_id))
  subject <- sbjm_subject_table(long, ids, data$baseline)
  if (lts) {
    survival <- sbjm_fit_survival(subject, data$baseline)
    support <- sbjm_support(subject, survival, tau, n_int = n_int)
  } else {
    survival <- .sbjm_fit_weibull(subject, data$baseline)
    support <- .sbjm_support_no_lts(subject, survival, quad_order)
    if (is.null(basis_boundary)) basis_boundary <- c(0, max(subject$fup_time))
    if (!is.numeric(basis_boundary) || length(basis_boundary) != 2L ||
        any(!is.finite(basis_boundary)) || basis_boundary[1L] < 0 ||
        basis_boundary[1L] >= basis_boundary[2L])
      stop("basis_boundary must be a finite increasing nonnegative interval.", call. = FALSE)
  }
  subject_data <- sbjm_subject_data(
    long, ids, data$markers, data$baseline
  )
  fit <- .sbjm_fit_core(
    subject_data, support, data$markers, data$baseline, tau,
    df = df, lambda = lambda, smoothing = smoothing, maxit = maxit,
    smoothing_scope = smoothing_scope, tol = tol, hfs_maxit = hfs_maxit,
    verbose = verbose, random = random,
    omega = omega, residual = residual_spec, lts = lts,
    basis_boundary = basis_boundary, basis_extension = mean_extrapolation
  )
  if (!lts) fit <- .sbjm_no_lts_diagnostics(fit, subject_data, subject,
                                           survival, support, quad_order)
  fit$qualified <- .sbjm_fit_qualified(fit)
  specification <- list(
    random = random, covariance = covariance, sharing = sharing,
    covariance_time = covariance_time, residual = residual,
    rank = if (covariance == "RR_DIAG") as.integer(rank) else NULL,
    df = as.integer(df), n_int = if (lts) as.integer(n_int) else NULL, smoothing = smoothing,
    smoothing_scope = smoothing_scope,
    lts = lts, survival_model = survival_model,
    mean_extrapolation = mean_extrapolation,
    basis_boundary = fit$basis_boundary,
    quad_order = if (lts) NULL else quad_order,
    quadrature_rule = if (lts) NULL else fit$quadrature$quadrature_rule,
    quadrature_power = if (lts) NULL else fit$quadrature$quadrature_power
  )
  structure(list(
    fit = fit, data = data, subject = subject, survival = survival,
    support = support, recipe = data$recipe, specification = specification,
    baseline_labels = stats::setNames(as.character(data$recipe$baseline_labels),
                                      data$baseline),
    backend = if (covariance_time == "constant") {
      "cpp_sbjm_batch"
    } else {
      "cpp_sbjm_batch_trend"
    }
  ), class = "spline_bjm")
}

#' @export
print.spline_bjm <- function(x, ...) {
  spec <- x$specification
  smoothing_scope <- if (is.null(spec$smoothing_scope)) {
    "pooled"
  } else {
    spec$smoothing_scope
  }
  cat("<spline_bjm>", length(x$data$markers), "markers;",
      spec$random, spec$covariance, tolower(spec$sharing),
      spec$covariance_time, "covariance\n")
  cat("  converged:", isTRUE(x$fit$converged),
      "  HFS:", isTRUE(x$fit$lambda_converged),
      "  qualified:", isTRUE(x$fit$qualified), "\n")
  cat("  smoothing:", spec$smoothing, smoothing_scope, "scope\n")
  if (identical(spec$lts, FALSE)) {
    cat("  no LTS; estimated Weibull survival; linear spline continuation\n")
    cat("  quadrature:", x$fit$quadrature$status, "\n")
  }
  invisible(x)
}
