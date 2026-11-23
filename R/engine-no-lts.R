# Full-support single-regime model. All survival inputs are observed records.
.sbjm_quad_order <- function(order, max_order = 1024L) {
  if (!is.numeric(order) || length(order) != 1L || !is.finite(order) ||
      order != as.integer(order) || order < 4L || order > max_order)
    stop('quad_order must be an integer from 4 through ', max_order, '.', call. = FALSE)
  as.integer(order)
}

.sbjm_legendre <- local({
  cache <- new.env(parent = emptyenv())
  function(order) {
    order <- .sbjm_quad_order(order, 2048L)
    key <- as.character(order)
    if (exists(key, envir = cache, inherits = FALSE)) return(cache[[key]])
    j <- seq_len(order - 1L)
    off <- j / sqrt(4 * j^2 - 1)
    J <- matrix(0, order, order)
    J[cbind(j, j + 1L)] <- off
    J[cbind(j + 1L, j)] <- off
    e <- eigen(J, symmetric = TRUE)
    ix <- order(e$values)
    ans <- list(q = (e$values[ix] + 1) / 2,
                w = e$vectors[1L, ix]^2)
    ans$w <- ans$w / sum(ans$w)
    if (any(ans$q <= 0 | ans$q >= 1 | ans$w <= 0))
      stop('invalid probability quadrature rule.', call. = FALSE)
    cache[[key]] <- ans
    ans
  }
})

.sbjm_fit_weibull <- function(subject, baseline) {
  if (anyDuplicated(subject$subject_id) || any(!is.finite(subject$fup_time)) ||
      any(subject$fup_time <= 0) || any(!subject$evt %in% c(0L, 1L)))
    stop('Weibull fitting requires one positive right-censored record per subject.', call. = FALSE)
  if (!any(subject$evt == 1L))
    stop('Weibull survival is unidentified without observed events.', call. = FALSE)
  f <- if (length(baseline)) stats::reformulate(baseline,
    response = 'Surv(fup_time, evt)') else
    stats::as.formula('Surv(fup_time, evt) ~ 1')
  environment(f) <- list2env(list(Surv = survival::Surv), parent = environment(f))
  X <- stats::model.matrix(stats::delete.response(stats::terms(f)), subject)
  if (qr(X)$rank != ncol(X))
    stop('Weibull survival design is rank deficient.', call. = FALSE)
  fit <- withCallingHandlers(survival::survreg(f, data = subject, dist = 'weibull',
    x = TRUE, y = TRUE, model = TRUE, control = survival::survreg.control(maxiter = 100L)),
    warning = function(w) stop('Weibull survival fit failed: ', conditionMessage(w), call. = FALSE))
  if (any(!is.finite(stats::coef(fit))) || !is.finite(fit$scale) || fit$scale <= 0 ||
      any(!is.finite(fit$var)) || min(eigen(fit$var, symmetric = TRUE,
        only.values = TRUE)$values) <= 0 || any(!is.finite(fit$loglik)))
    stop('Weibull survival fit is invalid or unidentified.', call. = FALSE)
  a <- stats::coef(fit)
  structure(list(model = fit, shape = 1 / fit$scale, aft = a,
    log_lambda = -unname(a[1L]) / fit$scale,
    ph = -a[-1L] / fit$scale, baseline = baseline,
    n_subject = nrow(subject)), class = 'sbjm_weibull')
}

.sbjm_weibull_eta <- function(fit, newdata) {
  if (!inherits(fit, 'sbjm_weibull')) stop('expected a fitted Weibull model.', call. = FALSE)
  eta <- as.numeric(stats::predict(fit$model, newdata = newdata, type = 'lp'))
  if (length(eta) != nrow(newdata) || any(!is.finite(eta)))
    stop('invalid Weibull survival prediction.', call. = FALSE)
  eta
}

.sbjm_weibull_hazard <- function(time, eta, shape) {
  if (anyNA(time) || any(time < 0) || !is.finite(eta) ||
      !is.finite(shape) || shape <= 0) stop('invalid Weibull arguments.', call. = FALSE)
  exp(shape * (log(time) - eta))
}

# A probability measure for (a,b), with its scale carried separately in log_mass.
# p sums to 1, not S(a)-S(b); this avoids underflow without losing survival mass.
.sbjm_weibull_interval <- function(eta, shape, a, b = Inf, order = 64L, power = 4L) {
  if (length(a) != 1L || !is.finite(a) || a < 0 || length(b) != 1L ||
      is.na(b) || b <= a) stop('invalid event-time integration interval.', call. = FALSE)
  if (length(power) != 1L || !power %in% c(1L, 4L))
    stop('supported internal quadrature powers are 1 and 4.', call. = FALSE)
  time_tolerance <- 8 * .Machine$double.eps * max(1, a, if (is.finite(b)) b else a)
  if (is.finite(b) && b - a <= time_tolerance)
    stop('event-time interval is below numerical resolution.', call. = FALSE)
  rule <- .sbjm_legendre(order)
  log_tail <- power * log1p(-rule$q)
  log_weight <- log(rule$w) + log(power) + (power - 1) * log1p(-rule$q)
  weight_sum <- sum(exp(log_weight))
  correction <- weight_sum - 1
  if (!is.finite(weight_sum) || abs(correction) > 1e-12)
    stop('transformed quadrature mass differs beyond roundoff.', call. = FALSE)
  log_weight <- log_weight - log(weight_sum)
  weight <- exp(log_weight)
  if (any(weight <= 0)) stop('quadrature weights underflowed.', call. = FALSE)
  Ha <- .sbjm_weibull_hazard(a, eta, shape)
  if (!is.finite(Ha)) stop('survival hazard overflow; no mass was discarded.', call. = FALSE)
  delta <- if (is.infinite(b)) Inf else if (a == 0) {
    .sbjm_weibull_hazard(b, eta, shape)
  } else Ha * expm1(shape * log1p((b - a) / a))
  fraction <- -expm1(-delta)
  if (!is.finite(fraction) || fraction <= 0)
    stop('survival interval mass is not numerically resolvable.', call. = FALSE)
  increment <- if (is.infinite(b)) {
    -log_tail
  } else if (delta < log(2)) {
    # Preserve tiny hazard increments instead of subtracting nearly equal logs.
    -log1p(-fraction * (-expm1(log_tail)))
  } else {
    second <- log(fraction) + log_tail
    mx <- pmax(-delta, second)
    -(mx + log(exp(-delta - mx) + exp(second - mx)))
  }
  u <- if (a > 0 && Ha > 0 && all(is.finite(increment / Ha))) {
    a + a * expm1(log1p(increment / Ha) / shape)
  } else exp(eta + log(Ha + increment) / shape)
  if (any(!is.finite(u) | u < a - time_tolerance) ||
      (is.finite(b) && any(u > b + time_tolerance)))
    stop('event-time quadrature nodes are outside numerical domain; no mass was discarded.', call. = FALSE)
  # Endpoint equality can be an unavoidable rounding of an interior node.
  # Evaluate the continuous density there and retain the positive weight.
  u <- pmax(u, a)
  if (is.finite(b)) u <- pmin(u, b)
  if (all(u == a) || (is.finite(b) && all(u == b)))
    stop('event-time quadrature nodes are not numerically resolvable.', call. = FALSE)
  log_mass <- -Ha + log(fraction)
  list(u = u, p = weight, log_mass = log_mass,
       log_p = log_mass + log_weight, left = a, right = b,
       quadrature_power = as.integer(power), weight_sum_correction = correction,
       endpoint_evaluations = sum(u == a | u == b))
}

.sbjm_quadrature_power <- function(fit) {
  power <- fit$quadrature$quadrature_power
  # Unmarked no-LTS development objects used the original uniform rule.
  if (is.null(power)) return(1L)
  if (length(power) != 1L || !power %in% c(1L, 4L))
    stop('unrecognized stored no-LTS quadrature power.', call. = FALSE)
  as.integer(power)
}

.sbjm_support_no_lts <- function(subject, survival, quad_order, power = 4L) {
  eta <- .sbjm_weibull_eta(survival, subject)
  nodes <- vector('list', nrow(subject))
  log_mass <- numeric(nrow(subject))
  correction <- numeric(nrow(subject)); endpoints <- integer(nrow(subject))
  for (i in seq_len(nrow(subject))) {
    if (subject$evt[i] == 1L) {
      nodes[[i]] <- data.frame(u = subject$fup_time[i], p = 1)
    } else {
      z <- .sbjm_weibull_interval(eta[i], survival$shape,
                                 subject$fup_time[i], order = quad_order, power = power)
      nodes[[i]] <- data.frame(u = z$u, p = z$p)
      log_mass[i] <- z$log_mass
      correction[i] <- z$weight_sum_correction; endpoints[i] <- z$endpoint_evaluations
    }
  }
  list(nodes = nodes, tail = numeric(nrow(subject)), log_mass = log_mass,
       measure = 'conditional on observed event/censoring record',
       quad_order = as.integer(quad_order),
       quadrature_rule = 'gauss_legendre_survival_power', quadrature_power = as.integer(power),
       weight_sum_correction = correction, endpoint_evaluations = endpoints)
}

.sbjm_no_lts_pass <- function(fit, sdat, support, backend = 'compiled') {
  kernel <- .sbjm_prediction_kernel(fit)
  cfg <- list(K = fit$K, q = fit$q, nD = fit$nD, nE = 0L,
    A = lapply(sdat, sbjm_X_tail, K = fit$K, p = fit$p),
    Bf = lapply(support$nodes, function(x) lapply(x$u, function(u) as.numeric(fit$Bfun(u)))),
    Zlist = lapply(sdat, kernel$random_design), omega_sharing = 'SHARED',
    residual_sharing = 'SHARED', residual_family = fit$residual$family)
  z <- list(theta = fit$theta, omega = fit$omega, residual = fit$residual,
    omega_trend = fit$omega_trend, residual_trend = fit$residual_trend)
  .sbjm_engine(cfg, sdat, support, backend)$pass(z)
}

.sbjm_no_lts_diagnostics <- function(fit, sdat, subject, survival, support,
                                      quad_order, tolerance = 1e-6) {
  power <- if (is.null(support$quadrature_power)) 1L else support$quadrature_power
  coarse <- .sbjm_no_lts_pass(fit, sdat, support)$ll_subject
  refined <- tryCatch({
    support2 <- .sbjm_support_no_lts(subject, survival, 2L * quad_order, power = power)
    .sbjm_no_lts_pass(fit, sdat, support2)$ll_subject
  }, error = identity)
  error <- if (inherits(refined, 'error')) conditionMessage(refined) else NULL
  discrepancy <- if (is.null(error)) abs(expm1(coarse - refined)) else
    rep(Inf, length(coarse))
  eta <- .sbjm_weibull_eta(survival, subject)
  log_survival <- -exp(survival$shape * (log(subject$fup_time) - eta))
  log_density <- log(survival$shape) - eta +
    (survival$shape - 1) * (log(subject$fup_time) - eta) + log_survival
  constants <- ifelse(subject$evt == 1L, log_density, log_survival)
  fit$loglik_conditional_longitudinal <- sum(coarse)
  fit$loglik_survival <- sum(constants)
  fit$loglik_joint <- sum(coarse + constants)
  fit$loglik_definition <- paste('prepared longitudinal response and observed survival;',
    'excludes the censoring law and response transformation Jacobians')
  fit$quadrature_ok <- is.null(error) && all(is.finite(discrepancy)) &&
    max(discrepancy) <= tolerance
  fit$quadrature <- list(order = quad_order, check_order = 2L * quad_order,
    quadrature_rule = 'gauss_legendre_survival_power', quadrature_power = power,
    max_abs_weight_sum_correction = max(abs(support$weight_sum_correction), 0),
    endpoint_evaluations = sum(support$endpoint_evaluations),
    tolerance = tolerance, max_relative_refinement_difference = max(discrepancy),
    subject_relative_refinement_difference = stats::setNames(discrepancy, subject$subject_id),
    refinement_error = error, status = if (fit$quadrature_ok) 'refinement check passed' else
      'quadrature accuracy not established')
  fit
}

.sbjm_logsumexp <- function(x) {
  if (!length(x) || anyNA(x) || any(x == Inf) || !is.finite(max(x)))
    stop('invalid log mixture weights; no mass was discarded.', call. = FALSE)
  m <- max(x)
  m + log(sum(exp(x - m)))
}

.sbjm_no_lts_components <- function(fit, sd, eta, shape, breaks, order) {
  kernel <- .sbjm_prediction_kernel(fit)
  Z <- kernel$random_design(sd)
  X <- sbjm_X_tail(sd, fit$K, fit$p)
  theta <- matrix(fit$theta, fit$df, fit$nD / fit$df)
  power <- .sbjm_quadrature_power(fit)
  parts <- lapply(seq_len(length(breaks) - 1L), function(j) {
    z <- .sbjm_weibull_interval(eta, shape, breaks[j], breaks[j + 1L], order, power = power)
    data.frame(u = z$u, log_p = z$log_p, interval = j,
               left = breaks[j], right = breaks[j + 1L],
               endpoint_evaluation = z$u == breaks[j] | z$u == breaks[j + 1L],
               weight_sum_correction = z$weight_sum_correction)
  })
  nodes <- do.call(rbind, parts)
  coefficient <- lapply(nodes$u, function(u) drop(crossprod(theta, as.numeric(fit$Bfun(u)))))
  states <- lapply(nodes$u, kernel$component_state, regime = 'finite')
  pieces <- lapply(seq_len(nrow(nodes)), function(j) {
    pc <- kernel$component_piece(sd, Z, drop(sd$y - X %*% coefficient[[j]]), states[[j]])
    if (!is.finite(pc$ll) || any(!is.finite(pc$m)) || any(!is.finite(pc$C)))
      stop('invalid no-LTS predictive component; no mass was discarded.', call. = FALSE)
    pc
  })
  # Remove the common log S(start) before normalization, preserving tiny tails.
  lw <- nodes$log_p + .sbjm_weibull_hazard(breaks[1L], eta, shape) +
    vapply(pieces, `[[`, numeric(1), 'll')
  interval_ll <- vapply(seq_len(length(breaks) - 1L), function(j)
    .sbjm_logsumexp(lw[nodes$interval == j]), numeric(1))
  list(nodes = nodes, coefficient = coefficient, states = states, pieces = pieces,
       log_weight = lw, interval_ll = interval_ll)
}

.sbjm_risk_no_lts <- function(fit, sdat, subject, survival, s, horizons, order) {
  if (length(s) != 1L || !is.finite(s) || s < 0 || !length(horizons) ||
      any(!is.finite(horizons) | horizons < 0) || any(!is.finite(s + horizons)))
    stop('no-LTS prediction requires finite nonnegative landmarks and horizons.', call. = FALSE)
  order <- .sbjm_quad_order(order)
  eta <- .sbjm_weibull_eta(survival, subject)
  boundary <- fit$basis_boundary[2L]
  breaks <- sort(unique(c(s, s + horizons,
    fit$basis_boundary[fit$basis_boundary > s], Inf)))
  right <- tail(breaks, -1L)
  out <- matrix(NA_real_, length(sdat), length(horizons),
    dimnames = list(names(sdat), paste0('h', horizons)))
  diagnostic <- vector('list', length(sdat))
  for (i in seq_along(sdat)) {
    x <- .sbjm_no_lts_components(fit, sdat[[i]], eta[i], survival$shape, breaks, order)
    total <- .sbjm_logsumexp(x$interval_ll)
    mass <- exp(x$interval_ll - total)
    for (j in seq_along(horizons)) out[i, j] <-
      min(1, sum(mass[right <= s + horizons[j]]))
    fine <- tryCatch(.sbjm_no_lts_components(fit, sdat[[i]], eta[i],
      survival$shape, breaks, 2L * order)$interval_ll, error = identity)
    discrepancy <- if (inherits(fine, 'error')) Inf else
      max(abs(expm1(x$interval_ll - fine)))
    diagnostic[[i]] <- data.frame(subject_id = as.character(subject$subject_id[i]),
      quadrature_ok = is.finite(discrepancy) && discrepancy <= 1e-6,
      quadrature_rule = 'gauss_legendre_survival_power', quadrature_power = .sbjm_quadrature_power(fit),
      quad_order = order, check_order = 2L * order,
      endpoint_evaluations = sum(x$nodes$endpoint_evaluation),
      max_abs_weight_sum_correction = max(abs(x$nodes$weight_sum_correction)),
      max_relative_refinement_difference = discrepancy,
      .sbjm_outside_basis_mass(s, fit$basis_boundary, eta[i], survival$shape,
        head(breaks, -1L), right, mass),
      refinement_error = if (inherits(fine, 'error')) conditionMessage(fine) else NA_character_)
  }
  attr(out, 'integration') <- do.call(rbind, diagnostic)
  out
}

.sbjm_biomarker_no_lts <- function(object, history, subject, s, horizon,
                                    markers, target, conditioning, order) {
  fit <- object$fit
  kernel <- .sbjm_prediction_kernel(fit)
  eta <- .sbjm_weibull_eta(object$survival, subject)
  output <- list(); diagnostics <- list()
  for (i in seq_along(history)) for (h in horizon) {
    lower <- if (conditioning == 'future') s + h else s
    # Splitting at the continuation boundary also resolves the change in curvature.
    breaks <- sort(unique(c(lower, fit$basis_boundary[fit$basis_boundary > lower], Inf)))
    z <- .sbjm_no_lts_components(fit, history[[i]], eta[i], object$survival$shape, breaks, order)
    log_w <- z$log_weight - .sbjm_logsumexp(z$log_weight)
    w <- exp(log_w)
    future <- list(y = rep(0, length(markers)), t = rep(s + h, length(markers)),
      mk = match(markers, object$data$markers), x = history[[i]]$x)
    Zf <- kernel$random_design(future); Xf <- sbjm_X_tail(future, fit$K, fit$p)
    for (j in seq_along(w)) {
      mu <- drop(Xf %*% z$coefficient[[j]] + Zf %*% z$pieces[[j]]$m)
      variance <- rowSums((Zf %*% z$pieces[[j]]$C) * Zf)
      if (target == 'measurement') variance <- variance + if (z$states[[j]]$family == 'COMMON')
        z$states[[j]]$variance[1L] else z$states[[j]]$variance[future$mk]
      if (any(!is.finite(mu)) || any(!is.finite(variance) | variance <= 0))
        stop('invalid no-LTS predictive moments; no mass was discarded.', call. = FALSE)
      output[[length(output) + 1L]] <- data.frame(
        subject_id = as.character(subject$subject_id[i]), landmark = s, horizon = h,
        time = s + h, marker = markers, component = j, event_time = z$nodes$u[j],
        interval_left = z$nodes$left[j], interval_right = z$nodes$right[j],
        weight = w[j], log_weight = log_w[j], mean = mu, sd = sqrt(variance))
    }
    fine <- tryCatch(.sbjm_no_lts_components(fit, history[[i]], eta[i],
      object$survival$shape, breaks, 2L * order)$interval_ll, error = identity)
    discrepancy <- if (inherits(fine, 'error')) Inf else
      max(abs(expm1(z$interval_ll - fine)))
    diagnostics[[length(diagnostics) + 1L]] <- data.frame(
      subject_id = as.character(subject$subject_id[i]), landmark = s, horizon = h,
      conditioning_integral_refinement_ok = is.finite(discrepancy) && discrepancy <= 1e-6,
      quadrature_rule = 'gauss_legendre_survival_power', quadrature_power = .sbjm_quadrature_power(fit),
      quad_order = order, check_order = 2L * order,
      endpoint_evaluations = sum(z$nodes$endpoint_evaluation),
      max_abs_weight_sum_correction = max(abs(z$nodes$weight_sum_correction)),
      max_relative_refinement_difference = discrepancy,
      target_measurement_time_above_event_time_basis = s + h > fit$basis_boundary[2L],
      .sbjm_outside_basis_mass(lower, fit$basis_boundary, eta[i], object$survival$shape,
        z$nodes$left, z$nodes$right, w),
      refinement_error = if (inherits(fine, 'error')) conditionMessage(fine) else NA_character_)
  }
  out <- do.call(rbind, output)
  attr(out, 'integration') <- do.call(rbind, diagnostics)
  out
}

.sbjm_first_moment_exists_certified <- function(object, markers, scale) {
  # Conservative sufficient conditions, not a necessary-and-sufficient tail test.
  trends <- c(object$fit$omega_trend$slope, object$fit$residual_trend$slope)
  constant <- !length(trends) || all(trends == 0)
  shape <- object$survival$shape
  vapply(markers, function(marker) {
    if (scale == 'model' || object$recipe$transform[[marker]]$name == 'identity')
      return(constant || shape > 1)
    constant && shape > 1
  }, logical(1))
}

.sbjm_outside_basis_mass <- function(lower, boundary, eta, shape, left, right, weight) {
  Hlower <- .sbjm_weibull_hazard(lower, eta, shape)
  below <- if (lower >= boundary[1L]) 0 else
    -expm1(-(.sbjm_weibull_hazard(boundary[1L], eta, shape) - Hlower))
  above <- if (lower >= boundary[2L]) 1 else
    exp(-(.sbjm_weibull_hazard(boundary[2L], eta, shape) - Hlower))
  posterior_below <- sum(weight[right <= boundary[1L]])
  posterior_above <- sum(weight[left >= boundary[2L]])
  data.frame(prior_mass_below_basis = below, prior_mass_above_basis = above,
    prior_mass_outside_basis = below + above,
    posterior_mass_below_basis = posterior_below,
    posterior_mass_above_basis = posterior_above,
    posterior_mass_outside_basis = posterior_below + posterior_above)
}
