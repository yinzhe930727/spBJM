.sbjm_biomarker_components <- function(object, history, subject, s, horizon,
                                      markers, target, conditioning, step) {
  fit <- object$fit
  kernel <- .sbjm_prediction_kernel(fit)
  edge <- sort(unique(c(seq(s, fit$tau, by = step), s + horizon, fit$tau)))
  a <- head(edge, -1L); b <- tail(edge, -1L); mid <- (a + b) / 2
  theta <- matrix(fit$theta[seq_len(fit$nD)], fit$df, fit$nE)
  coefficient <- c(lapply(mid, function(u) drop(crossprod(theta, as.numeric(fit$Bfun(u))))),
    list(fit$theta[fit$nD + seq_len(fit$nE)]))
  states <- c(lapply(mid, kernel$component_state, regime = "finite"),
    list(kernel$component_state(NA_real_, "tail")))
  S <- sbjm_surv(object$survival, subject, c(a, b, fit$tau))
  output <- list()
  for (i in seq_along(history)) {
    sd <- history[[i]]
    Z <- kernel$random_design(sd)
    X <- sbjm_X_tail(sd, fit$K, fit$p)
    pieces <- lapply(seq_along(states), function(j) {
      kernel$component_piece(sd, Z, drop(sd$y - X %*% coefficient[[j]]), states[[j]])
    })
    mass <- c(pmax(S[i, seq_along(a)] - S[i, length(a) + seq_along(b)], 0),
      S[i, 2L * length(a) + 1L])
    lw <- log(mass) + vapply(pieces, `[[`, numeric(1), "ll")
    for (h in horizon) {
      keep <- if (conditioning == "future") c(a >= s + h - 1e-12, TRUE) else
        rep(TRUE, length(lw))
      keep <- which(keep & is.finite(lw))
      if (!length(keep)) stop("zero posterior survival support at the requested time.",
                              call. = FALSE)
      w <- exp(lw[keep] - max(lw[keep])); w <- w / sum(w)
      future <- list(y = rep(0, length(markers)), t = rep(s + h, length(markers)),
        mk = match(markers, object$data$markers), x = sd$x)
      Zf <- kernel$random_design(future)
      Xf <- sbjm_X_tail(future, fit$K, fit$p)
      for (k in seq_along(keep)) {
        j <- keep[k]
        mean <- drop(Xf %*% coefficient[[j]] + Zf %*% pieces[[j]]$m)
        variance <- rowSums((Zf %*% pieces[[j]]$C) * Zf)
        if (target == "measurement") variance <- variance +
          if (states[[j]]$family == "COMMON") states[[j]]$variance[1L] else
            states[[j]]$variance[future$mk]
        if (any(!is.finite(variance) | variance <= 0))
          stop("future conditional variances must be positive.", call. = FALSE)
        output[[length(output) + 1L]] <- data.frame(
          subject_id = as.character(subject$subject_id[i]), landmark = s,
          horizon = h, time = s + h, marker = markers,
          component = j, event_time = c(mid, Inf)[j],
          interval_left = c(a, fit$tau)[j], interval_right = c(b, Inf)[j],
          weight = w[k], mean = mean, sd = sqrt(variance))
      }
    }
  }
  do.call(rbind, output)
}

#' Predict a future biomarker density conditional on remaining event-free
#'
#' Returns pointwise marginal densities using all available marker history at
#' the landmark. The default target is the future measurement distribution
#' conditional on survival to each future time, as in Li et al. (2026), Eq. (3).
#' A sequence of these densities does not define a joint trajectory law for
#' a single population surviving to the last requested time.
#'
#' @param object A model from [sbjm_fit()].
#' @param newdata `NULL`, compatible prepared data, or raw data using the training
#'   recipe. Outcome columns may be omitted. Only histories through the landmark
#'   enter prediction; future outcomes are not used to select future survivors.
#' @param landmark One or more nonnegative landmark times.
#' @param horizon Positive horizons with `landmark + horizon <= tau` in LTS
#'   mode. No-LTS mode permits any finite positive prediction time.
#' @param markers Target marker names; `NULL` returns all fitted markers.
#' @param type `"density"` returns a reusable mixture object. `"mean"`, `"median"`,
#'   `"mode"`, or `"quantile"` returns a summary data frame.
#' @param probs Probabilities for quantile summaries.
#' @param target `"measurement"` includes future residual noise; `"latent"`
#'   excludes future residual noise on the model scale.
#' @param conditioning `"future"` (default) conditions on being event-free at
#'   the prediction time. `"landmark"` is an explicitly model-defined post-event
#'   extrapolation comparator, not the target for biomarkers truncated by events.
#' @param scale `"response"` undoes standardization and identity/log/log1p
#'   transformations. `"model"` retains standardized transformed units. Other
#'   transformations require model-scale output. For latent output, the response
#'   scale is the inverse transform of the latent process, not a noisy mean.
#' @param step Width of event-time integration intervals. The calculation uses
#'   survival probability masses and midpoint longitudinal components, with a
#'   separate pooled tail component. Reduce `step` to assess integration error.
#'   For a no-LTS model, an explicit `step` is rejected.
#' @param quad_order No-LTS probability-quadrature order; `NULL` uses the fitting
#'   order. Integrates over the full future event-time tail. Q-versus-2Q checks
#'   in `integration` assess the conditioning integrals, not errors in every
#'   density, quantile, or moment. Refine summaries separately when needed.
#'
#' @return An `sbjm_biomarker_prediction` object containing Gaussian mixture
#'   components on the model scale and the training recipe; or a summary data
#'   frame if `type` selects a point/quantile summary. [summary()] and
#'   [as.data.frame()] derive summaries and density/CDF tables from the same
#'   object. These are plug-in predictive distributions, not parameter-uncertainty
#'   intervals. Mode is a numerical global-mode search and may be nonunique.
#'   No-LTS output records a conservative tail-moment existence check. Model-scale
#'   means are certified when variance trends are constant or Weibull shape
#'   exceeds 1; log/log1p response-scale means require constant trends and shape
#'   greater than 1. Uncertified means return `NA` with a warning. Certification
#'   of existence is distinct from numerical accuracy of a quadrature sum.
#'   `first_moment_exists_certified`, conditioning-integral diagnostics, and
#'   `summary_accuracy` report these distinct questions. No-LTS components retain
#'   normalized log weights for stable inverse-log means; unrepresentable final
#'   means carry `numerical_status = "numerical_overflow"`. Extrapolation metadata
#'   reports event-time probability below and above both spline boundaries.
#' @references Li W, Wang S, Yin Z, et al. (2026). Backward joint model for the
#'   joint dynamic prediction of time-to-event and longitudinal data: basic
#'   formulation and new developments. Lifetime Data Analysis 32, 46.
#'   \doi{10.1007/s10985-026-09725-x}
#' @export
sbjm_predict_biomarker <- function(object, newdata = NULL, landmark, horizon,
    markers = NULL, type = c("density", "mean", "median", "mode", "quantile"),
    probs = c(.025, .5, .975), target = c("measurement", "latent"),
    conditioning = c("future", "landmark"), scale = c("response", "model"),
    step = .25, quad_order = NULL) {
  if (!inherits(object, "spline_bjm")) stop("object must be a spline_bjm model.")
  no_lts <- identical(object$fit$lts, FALSE)
  if (no_lts) {
    if (!missing(step)) stop("use quad_order instead of step with no-LTS models.", call. = FALSE)
    if (is.null(quad_order)) quad_order <- object$fit$quadrature$order
    quad_order <- .sbjm_quad_order(quad_order)
  } else if (!is.null(quad_order)) stop("quad_order is for no-LTS models.", call. = FALSE)
  type <- match.arg(type); target <- match.arg(target)
  conditioning <- match.arg(conditioning); scale <- match.arg(scale)
  if (is.null(markers)) markers <- object$data$markers
  if (!length(markers) || anyNA(markers) || anyDuplicated(markers) ||
      any(!markers %in% object$data$markers)) stop("unknown or repeated target markers.")
  if (!length(landmark) || any(!is.finite(landmark) | landmark < 0) ||
      !length(horizon) || any(!is.finite(horizon) | horizon <= 0) ||
      (!no_lts && any(outer(landmark, horizon, `+`) > object$fit$tau)) ||
      any(!is.finite(outer(landmark, horizon, `+`))) ||
      length(step) != 1L || !is.finite(step) || step <= 0)
    stop("require 0 <= landmark < landmark + horizon <= tau and positive step.")
  if (scale == "response" && any(!vapply(object$recipe$transform[markers],
      `[[`, character(1), "name") %in% c("identity", "log", "log1p")))
    stop("response-scale prediction supports identity, log and log1p; use scale = 'model'.")
  data <- if (is.null(newdata)) object$data else if (inherits(newdata, "sbjm_data")) {
    if (!identical(newdata$recipe, object$recipe)) stop("newdata must use the training recipe.")
    newdata
  } else .sbjm_prepare_impl(newdata, recipe = object$recipe, require_outcome = FALSE)
  ids <- unique(as.character(data$data$subject_id))
  all_subject <- sbjm_subject_table(data$data, ids, data$baseline)
  components <- lapply(unique(landmark), function(s) {
    subject <- all_subject[all_subject$fup_time > s, , drop = FALSE]
    if (!nrow(subject)) stop("no subjects are at risk at the landmark.")
    history <- sbjm_subject_data(data$data, subject$subject_id,
      data$markers, data$baseline, cutoff = s)
    if (any(vapply(history, function(x) is.null(x) || !length(x$y), logical(1))))
      stop("all subjects need marker history through the landmark.")
    if (no_lts) {
      .sbjm_biomarker_no_lts(object, history, subject, s, sort(unique(horizon)),
        markers, target, conditioning, quad_order)
    } else .sbjm_biomarker_components(object, history, subject, s, sort(unique(horizon)),
        markers, target, conditioning, step)
  })
  out <- structure(list(components = do.call(rbind, components), recipe = object$recipe,
    scale = scale, target = target, conditioning = conditioning, step = step),
    class = "sbjm_biomarker_prediction")
  if (no_lts) {
    out$integration <- do.call(rbind, lapply(components, attr, "integration"))
    out$quad_order <- quad_order
    out$quadrature_rule <- "gauss_legendre_survival_power"
    out$quadrature_power <- .sbjm_quadrature_power(object$fit)
    out$step <- NULL
    out$first_moment_exists_certified <- .sbjm_first_moment_exists_certified(object, markers, scale)
    out$moment_note <- "Conservative first-moment existence check, distinct from quadrature accuracy; failure to certify does not establish divergence."
    out$summary_accuracy <- "not assessed; refine the requested mean, density or quantile separately"
  }
  if (type == "density") out else summary(out, type = type, probs = probs)
}

.sbjm_biomarker_groups <- function(x) {
  d <- x$components
  split(d, interaction(d$subject_id, d$landmark, d$horizon, d$marker, drop = TRUE))
}

.sbjm_biomarker_distribution <- function(d, x) {
  if (!is.null(x$moment_certified) && is.null(x$first_moment_exists_certified))
    stop("Regenerate this older no-LTS predictive mixture from its fitted model to preserve log weights.", call. = FALSE)
  marker <- d$marker[1L]
  mu <- d$mean; sigma <- d$sd; w <- d$weight
  log_w <- if (is.null(d$log_weight)) log(w) else d$log_weight
  transform <- "identity"
  if (x$scale == "response") {
    mu <- x$recipe$marker_center[[marker]] + x$recipe$marker_scale[[marker]] * mu
    sigma <- x$recipe$marker_scale[[marker]] * sigma
    transform <- x$recipe$transform[[marker]]$name
  }
  logarithmic <- transform %in% c("log", "log1p")
  shift <- as.numeric(transform == "log1p")
  inverse <- function(z) if (logarithmic) exp(z) - shift else z
  logdensity <- function(y) {
    vapply(y, function(v) {
      if (logarithmic && v + shift <= 0) return(-Inf)
      z <- if (logarithmic) log(v + shift) else v
      lp <- log_w + stats::dnorm(z, mu, sigma, log = TRUE)
      m <- max(lp)
      if (!is.finite(m)) return(m)
      m + log(sum(exp(lp - m))) - if (logarithmic) z else 0
    }, numeric(1))
  }
  cdf <- function(y) vapply(y, function(v) {
    if (logarithmic && v + shift <= 0) return(0)
    z <- if (logarithmic) log(v + shift) else v
    sum(w * stats::pnorm(z, mu, sigma))
  }, numeric(1))
  quantile <- function(p) vapply(p, function(prob) {
    if (prob == 0) return(if (logarithmic) -shift else -Inf)
    if (prob == 1) return(Inf)
    bounds <- range(stats::qnorm(prob, mu, sigma))
    z <- if (diff(bounds) < 1e-12 * max(1, abs(bounds))) mean(bounds) else stats::uniroot(
      function(z) sum(w * stats::pnorm(z, mu, sigma)) - prob,
      bounds + c(-1, 1) * 1e-10 * max(1, abs(bounds), sigma), tol = 1e-10)$root
    inverse(z)
  }, numeric(1))
  mean_status <- "finite"
  if (!is.null(x$first_moment_exists_certified) &&
      !isTRUE(x$first_moment_exists_certified[[marker]])) {
    mean <- NA_real_
    mean_status <- "first_moment_not_certified"
  } else if (logarithmic && !is.null(d$log_weight)) {
    # Preserve tiny probabilities before exponentiation; 0 * Inf is not a mean.
    terms <- log_w + mu + sigma^2 / 2
    if (anyNA(terms) || any(terms == Inf)) {
      mean <- NA_real_
      mean_status <- "numerical_overflow"
    } else {
      L <- .sbjm_logsumexp(terms)
      if (L > log(.Machine$double.xmax)) {
        mean <- Inf
        mean_status <- "numerical_overflow"
      } else {
        mean <- if (shift == 1) expm1(L) else exp(L)
        if (shift == 0 && mean == 0) mean_status <- "numerical_underflow"
      }
    }
  } else {
    # Preserve the legacy LTS summary arithmetic.
    mean <- sum(w * if (logarithmic) exp(mu + sigma^2 / 2) - shift else mu)
    if (!is.finite(mean)) mean_status <- "numerical_overflow"
  }
  mode <- function() {
    # Search in unstandardized transformed coordinates; include the Jacobian.
    # A mixture mode lies between its component modes in these coordinates.
    centres <- if (logarithmic) mu - sigma^2 else mu
    bounds <- range(centres)
    if (diff(bounds) == 0) return(inverse(bounds[1L]))
    grid <- sort(unique(c(seq(bounds[1], bounds[2], length.out = 513L),
      as.vector(outer(sigma, c(-2, -1, -.25, 0, .25, 1, 2), `*`) + centres))))
    grid <- sort(unique(c(bounds, grid[grid > bounds[1] & grid < bounds[2]])))
    objective <- function(z) {
      lp <- log_w + stats::dnorm(z, mu, sigma, log = TRUE)
      m <- max(lp)
      m + log(sum(exp(lp - m))) - if (logarithmic) z else 0
    }
    val <- vapply(grid, objective, numeric(1))
    idx <- which(val >= c(-Inf, head(val, -1)) & val >= c(tail(val, -1), -Inf))
    candidates <- c(bounds, vapply(idx, function(j) stats::optimize(objective,
      c(grid[max(1, j - 1)], grid[min(length(grid), j + 1)]),
      maximum = TRUE, tol = 1e-10)$maximum, numeric(1)))
    inverse(candidates[which.max(vapply(candidates, objective, numeric(1)))])
  }
  list(logdensity = logdensity, cdf = cdf, quantile = quantile, mean = mean,
       mean_status = mean_status, mode = mode)
}

#' Summarize a future biomarker predictive density
#' @param object An object from [sbjm_predict_biomarker()].
#' @param type One of `"mean"`, `"median"`, `"mode"`, or `"quantile"`.
#' @param probs Probabilities in `[0, 1]` for quantile summaries.
#' @param ... Unused.
#' @return A data frame identifying subjects, times, markers and estimates.
#' @export
summary.sbjm_biomarker_prediction <- function(object,
    type = c("mean", "median", "mode", "quantile"), probs = c(.025, .5, .975), ...) {
  if (length(list(...))) stop("unused summary arguments.")
  type <- match.arg(type)
  if (type == "mean" && !is.null(object$first_moment_exists_certified) && any(!object$first_moment_exists_certified))
    warning("Tail moment not certified for some markers; mean returned as NA. Use density/quantiles and assess quadrature accuracy.", call. = FALSE)
  if (!length(probs) || any(!is.finite(probs) | probs < 0 | probs > 1))
    stop("probs must lie in [0, 1].")
  out <- lapply(.sbjm_biomarker_groups(object), function(d) {
    dist <- .sbjm_biomarker_distribution(d, object)
    value <- switch(type, mean = dist$mean, median = dist$quantile(.5),
      mode = dist$mode(), quantile = dist$quantile(probs))
    result <- data.frame(d[rep(1L, length(value)), c("subject_id", "landmark", "horizon", "time", "marker")],
      summary = type, probability = if (type == "quantile") probs else NA_real_,
      estimate = value, scale = object$scale, target = object$target,
      conditioning = object$conditioning, row.names = NULL)
    if (!is.null(object$first_moment_exists_certified)) {
      result$first_moment_exists_certified <- object$first_moment_exists_certified[[d$marker[1L]]]
      result$summary_accuracy <- "not_assessed"
      result$numerical_status <- if (type == "mean") dist$mean_status else
        if (all(is.finite(value))) "finite" else "nonfinite"
    }
    result
  })
  out <- do.call(rbind, unname(out))
  if (type == "mean" && !is.null(out$numerical_status) &&
      any(out$numerical_status == "numerical_overflow"))
    warning("The predictive mean exceeded numerical range; see numerical_status.", call. = FALSE)
  out
}

#' Tabulate future biomarker predictive densities and distribution functions
#' @param x An object from [sbjm_predict_biomarker()].
#' @param row.names,optional Standard data-frame arguments; unused.
#' @param ... Unused.
#' @param values Evaluation points on the requested output scale. `NULL` uses
#'   201 points spanning the 0.001 to 0.999 quantiles for each density. This
#'   default table omits extreme tails; the underlying mixture retains them.
#' @return A data frame containing `value`, `density`, `log_density` and `cdf`.
#' @export
as.data.frame.sbjm_biomarker_prediction <- function(x, row.names = NULL,
    optional = FALSE, ..., values = NULL) {
  if (length(list(...))) stop("unused density-table arguments.")
  if (!is.null(values) && (!length(values) || any(!is.finite(values))))
    stop("values must be finite evaluation points.")
  out <- lapply(.sbjm_biomarker_groups(x), function(d) {
    dist <- .sbjm_biomarker_distribution(d, x)
    v <- values
    if (is.null(v)) {
      bounds <- dist$quantile(c(.001, .999))
      v <- seq(bounds[1], bounds[2], length.out = 201L)
    }
    ld <- dist$logdensity(v)
    data.frame(d[rep(1L, length(v)), c("subject_id", "landmark", "horizon", "time", "marker")],
      value = v, density = exp(ld), log_density = ld, cdf = dist$cdf(v),
      scale = x$scale, target = x$target, conditioning = x$conditioning, row.names = NULL)
  })
  do.call(rbind, unname(out))
}

#' @export
print.sbjm_biomarker_prediction <- function(x, ...) {
  cat("<sbjm_biomarker_prediction>", length(.sbjm_biomarker_groups(x)),
      "pointwise densities\n")
  cat("  conditioning:", x$conditioning, "; target:", x$target,
      "; scale:", x$scale, "\n")
  cat("  Use summary(x, type = 'mean'/'mode'/'quantile') or as.data.frame(x).\n")
  invisible(x)
}
