.sbjm_prediction_data <- function(x) {
  pieces <- lapply(x$panels, function(panel) {
    n <- nrow(panel$subject)
    h <- length(panel$horizon)
    data.frame(
      subject_id = rep(as.character(panel$subject$subject_id), times = h),
      landmark = panel$landmark,
      horizon = rep(panel$horizon, each = n),
      risk = as.vector(panel$risk),
      fup_time = rep(panel$subject$fup_time, times = h),
      event = rep(panel$subject$evt, times = h),
      stringsAsFactors = FALSE
    )
  })
  out <- do.call(rbind, pieces)
  rownames(out) <- NULL
  out
}

#' Dynamic event-risk prediction
#'
#' @param object A model returned by [sbjm_fit()].
#' @param newdata `NULL`, compatible `sbjm_data`, or raw data matching the
#'   training recipe. Outcome columns may be omitted for prospective use.
#' @param landmark One or more landmark times.
#' @param horizon One or more prediction horizons, each satisfying
#'   `landmark + horizon <= tau` with LTS. Without LTS, finite nonnegative
#'   horizons are supported, including beyond the training boundary.
#' @param step LTS integration-grid spacing. An explicit value is rejected
#'   without LTS; use `quad_order` instead.
#' @param quad_order No-LTS probability-quadrature order per prediction interval;
#'   `NULL` uses the fitting order. Each panel includes Q-versus-2Q conditioning
#'   integral diagnostics and prior/posterior mass beyond the spline boundary.
#' @param ... Unused.
#'
#' @return A `spline_bjm_prediction` object. Use [as.data.frame()] for a tidy
#'   representation.
#'   No-LTS risks use a positive mixture over requested horizon intervals and
#'   the remaining infinite interval. Failed refinement checks are recorded in
#'   `panels[[i]]$integration`; the returned risks remain approximate.
#' @export
predict.spline_bjm <- function(object, newdata = NULL, landmark, horizon,
                               step = 0.25, ..., quad_order = NULL) {
  if (length(list(...))) stop("unused arguments in predict().", call. = FALSE)
  if (!inherits(object, "spline_bjm")) {
    stop("object must be a spline_bjm model.", call. = FALSE)
  }
  no_lts <- identical(object$fit$lts, FALSE)
  if (no_lts) {
    if (!missing(step)) stop("use quad_order instead of step with no-LTS models.", call. = FALSE)
    if (is.null(quad_order)) quad_order <- object$fit$quadrature$order
    quad_order <- .sbjm_quad_order(quad_order)
  } else if (!is.null(quad_order)) stop("quad_order is for no-LTS models.", call. = FALSE)
  data <- if (is.null(newdata)) {
    object$data
  } else if (inherits(newdata, "sbjm_data")) {
    if (!identical(newdata$recipe, object$recipe)) {
      stop("newdata was not prepared with the model's recipe.", call. = FALSE)
    }
    newdata
  } else {
    .sbjm_prepare_impl(
      newdata, recipe = object$recipe, require_outcome = FALSE
    )
  }
  landmark <- as.numeric(landmark)
  horizon <- sort(unique(as.numeric(horizon)))
  if (!length(landmark) || any(!is.finite(landmark)) ||
      !length(horizon) || any(!is.finite(horizon)) ||
      any(if (no_lts) horizon < 0 else horizon <= 0) ||
      length(step) != 1L || !is.finite(step) || step <= 0) {
    stop("landmark, horizon, and step must be finite valid times.",
         call. = FALSE)
  }
  ids <- unique(as.character(data$data$subject_id))
  all_subject <- sbjm_subject_table(data$data, ids, data$baseline)
  panels <- lapply(landmark, function(s) {
    subject <- all_subject[all_subject[["fup_time"]] > s, ]
    if (!nrow(subject)) stop("no subjects are at risk at landmark ", s, ".",
                             call. = FALSE)
    history <- sbjm_subject_data(
      data$data, subject$subject_id, data$markers, data$baseline, cutoff = s
    )
    empty <- vapply(history, function(x) is.null(x) || !length(x$y), logical(1))
    if (any(empty)) {
      stop("subjects have no marker history by landmark ", s, ": ",
           paste(utils::head(subject$subject_id[empty], 5L), collapse = ", "),
           ".", call. = FALSE)
    }
    risk <- .sbjm_risk_core(
      object$fit, history, subject, object$survival, s, horizon, step, quad_order
    )
    if (any(!is.finite(risk)) || any(risk < 0 | risk > 1)) {
      stop("prediction produced invalid risks at landmark ", s, ".",
           call. = FALSE)
    }
    if (ncol(risk) > 1L && any(t(apply(risk, 1L, diff)) < -1e-10)) {
      stop("prediction risk is not monotone in horizon.", call. = FALSE)
    }
    panel <- list(
      landmark = s, horizon = horizon, risk = risk, subject = subject,
      outcome_observed = isTRUE(data$outcome_observed)
    )
    if (no_lts) {
      panel$integration <- attr(risk, "integration")
      attr(panel$risk, "integration") <- NULL
      panel$extrapolated_horizon <- s + horizon > object$fit$basis_boundary[2L]
      panel$quad_order <- quad_order
    }
    panel
  })
  structure(list(
    panels = panels, specification = object$specification,
    baseline = object$data$baseline,
    training_subject = object$subject,
    outcome_observed = isTRUE(data$outcome_observed)
  ), class = "spline_bjm_prediction")
}

#' @export
as.data.frame.spline_bjm_prediction <- function(x, ...) {
  .sbjm_prediction_data(x)
}

#' @export
print.spline_bjm_prediction <- function(x, ...) {
  n <- sum(vapply(x$panels, function(panel) nrow(panel$subject), integer(1)))
  cat("<spline_bjm_prediction>", length(x$panels), "landmark panel(s),",
      n, "subject-panels,", length(x$panels[[1L]]$horizon), "horizons\n")
  invisible(x)
}
