# Parametric-bootstrap comparator for the frozen constancy statistic.
#
# The bootstrap is deliberately conditional on the realized visit, baseline,
# event, and censoring design.  It simulates Gaussian longitudinal responses
# from the fitted constant RIS/RI null, refits that null in every bootstrap
# sample, and recomputes the unchanged statistic with the observed ordering
# weights q held fixed.  Thus it is a parametric calibration under the stronger
# Gaussian mixed-model null; it is not an exact reference under the broader
# moment null targeted by the Rademacher calibration.

.bjm_screen_match_multipliers <- function(multipliers, ids, B) {
  if (!is.matrix(multipliers) || ncol(multipliers) != B ||
      any(!is.finite(multipliers)) || any(!multipliers %in% c(-1, 1))) {
    stop("multipliers must be a finite +/-1 matrix with B columns.",
         call. = FALSE)
  }
  if (!is.null(rownames(multipliers))) {
    index <- match(ids, rownames(multipliers))
    if (anyNA(index)) {
      stop("named multipliers do not cover every analyzed subject.",
           call. = FALSE)
    }
    return(multipliers[index, , drop = FALSE])
  }
  if (nrow(multipliers) != length(ids)) {
    stop("unnamed multipliers must have one row per analyzed subject.",
         call. = FALSE)
  }
  multipliers
}

.bjm_screen_rademacher_calibration <- function(
    fit, statistic, ids, B, seed, multipliers = NULL) {
  k <- length(fit$beta)
  mean_influence <- .bjm_screen_constancy_influence_block(
    fit, statistic, seq_len(k), "mean"
  )$L
  covariance_influence <- .bjm_screen_constancy_influence_block(
    fit, statistic, k + seq_along(fit$par), "covariance"
  )$L
  if (!is.null(multipliers)) {
    multipliers <- .bjm_screen_match_multipliers(multipliers, ids, B)
  }
  draws <- data.frame(
    replicate = seq_len(B), statistic = numeric(B), mean = numeric(B),
    covariance = numeric(B), stringsAsFactors = FALSE
  )
  if (B) {
    if (is.null(multipliers)) {
      state <- .bjm_screen_rng_streams(seed, "Rademacher multipliers")[[1L]]
      multipliers <- .bjm_screen_stream_eval(
        state,
        matrix(sample(c(-1, 1), length(ids) * B, replace = TRUE),
               nrow = length(ids), ncol = B)
      )
    }
    chunk <- split(seq_len(B), ceiling(seq_len(B) / 1000L))
    for (ix in chunk) {
      multiplier <- multipliers[, ix, drop = FALSE]
      mean_process <- crossprod(mean_influence, multiplier)
      covariance_process <- crossprod(covariance_influence, multiplier)
      draws$mean[ix] <- colSums(mean_process^2)
      draws$covariance[ix] <- colSums(covariance_process^2)
      draws$statistic[ix] <- draws$mean[ix] + draws$covariance[ix]
    }
  }
  observed <- c(
    statistic = statistic$statistic, mean = statistic$mean,
    covariance = statistic$covariance
  )
  summarize <- function(component) {
    exceedances <- if (B) {
      sum(draws[[component]] >= observed[[component]] - 1e-12)
    } else NA_integer_
    interval <- if (B) stats::binom.test(exceedances, B)$conf.int else
      c(NA_real_, NA_real_)
    data.frame(
      component = component, observed = observed[[component]],
      exceedances = exceedances,
      p_value = if (B) (1 + exceedances) / (B + 1) else NA_real_,
      p_mc_lower = interval[1L], p_mc_upper = interval[2L],
      stringsAsFactors = FALSE
    )
  }
  list(
    summary = do.call(rbind, lapply(names(observed), summarize)),
    draws = draws
  )
}

.bjm_screen_simulate_null_subjects <- function(
    subjects, fit, random, state, restandardize = TRUE) {
  answer <- .bjm_screen_stream_eval(state, {
    random_root <- if (nrow(fit$covariance$G)) {
      t(chol(fit$covariance$G))
    } else matrix(numeric(), 0L, 0L)
    residual_sd <- sqrt(fit$covariance$residual)
    lapply(subjects, function(subject) {
      z <- stats::rnorm(ncol(subject$Z))
      random_effect <- drop(random_root %*% z)
      simulated <- subject
      simulated$y <- drop(subject$X %*% fit$beta) +
        drop(subject$Z %*% random_effect) +
        stats::rnorm(length(subject$y), sd = residual_sd)
      simulated
    })
  })
  if (isTRUE(restandardize)) {
    values <- unlist(lapply(answer, `[[`, "y"), use.names = FALSE)
    scale <- stats::sd(values)
    if (!is.finite(scale) || scale <= 0) {
      stop("a parametric bootstrap sample has zero or invalid variation.",
           call. = FALSE)
    }
    center <- mean(values)
    answer <- lapply(answer, function(subject) {
      subject$y <- (subject$y - center) / scale
      subject
    })
  }
  answer
}

.bjm_screen_refit_bootstrap <- function(subjects, random, maxit, start) {
  first <- tryCatch(
    .bjm_screen_constancy_fit(subjects, random, maxit, start = start),
    error = base::identity
  )
  if (!inherits(first, "error") && isTRUE(first$qualified)) {
    return(list(fit = first, retried = FALSE, error = ""))
  }
  second <- tryCatch(
    .bjm_screen_constancy_fit(subjects, random, maxit, start = NULL),
    error = base::identity
  )
  if (!inherits(second, "error") && isTRUE(second$qualified)) {
    return(list(fit = second, retried = TRUE, error = ""))
  }
  diagnostics <- function(value) {
    if (inherits(value, "error")) return(conditionMessage(value))
    sprintf(
      paste0("unqualified fit: convergence=%s boundary=%s score=%.3g ",
             "information_rcond=%.3g G_ratio=%.3g"),
      value$convergence, value$at_boundary, value$standardized_score,
      value$information_rcond, value$random_effect_ratio
    )
  }
  list(
    fit = NULL, retried = TRUE,
    error = paste("warm start:", diagnostics(first),
                  "default starts:", diagnostics(second))
  )
}

.bjm_screen_parametric_calibration <- function(
    all_subjects, analysis_ids, observed_fit, observed_order,
    observed_statistic, B, seed, random, maxit, trim, grid_points,
    restandardize = TRUE, max_attempts = B + 20L) {
  streams <- .bjm_screen_rng_streams(
    seed, sprintf("parametric bootstrap attempt %06d", seq_len(max_attempts))
  )
  attempts <- data.frame(
    attempt = seq_len(max_attempts), accepted_rank = rep(NA_integer_, max_attempts),
    valid = rep(FALSE, max_attempts), retried = rep(FALSE, max_attempts),
    statistic = rep(NA_real_, max_attempts), mean = rep(NA_real_, max_attempts),
    covariance = rep(NA_real_, max_attempts), error = rep("", max_attempts),
    stringsAsFactors = FALSE
  )
  accepted <- 0L
  attempts_used <- 0L
  for (attempt in seq_len(max_attempts)) {
    if (accepted >= B) break
    attempts_used <- attempt
    result <- tryCatch({
      simulated_all <- .bjm_screen_simulate_null_subjects(
        all_subjects, observed_fit, random, streams[[attempt]], restandardize
      )
      simulated_analysis <- simulated_all[analysis_ids]
      if (length(simulated_analysis) != length(analysis_ids) ||
          any(vapply(simulated_analysis, is.null, logical(1L)))) {
        stop("the bootstrap subject map does not match the analysis set.",
             call. = FALSE)
      }
      refit <- .bjm_screen_refit_bootstrap(
        simulated_analysis, random, maxit, observed_fit$par
      )
      if (is.null(refit$fit)) stop(refit$error, call. = FALSE)
      value <- .bjm_screen_constancy_statistic(
        refit$fit, observed_order, trim, grid_points
      )
      list(value = value, retried = refit$retried)
    }, error = base::identity)
    if (inherits(result, "error")) {
      attempts$error[attempt] <- conditionMessage(result)
    } else {
      accepted <- accepted + 1L
      attempts$accepted_rank[attempt] <- accepted
      attempts$valid[attempt] <- TRUE
      attempts$retried[attempt] <- result$retried
      attempts$statistic[attempt] <- result$value$statistic
      attempts$mean[attempt] <- result$value$mean
      attempts$covariance[attempt] <- result$value$covariance
    }
  }
  attempts <- attempts[seq_len(attempts_used), , drop = FALSE]
  draws <- attempts[attempts$valid, , drop = FALSE]
  draws$replicate <- draws$accepted_rank
  draws <- draws[, c(
    "replicate", "attempt", "valid", "retried", "statistic", "mean",
    "covariance", "error"
  ), drop = FALSE]
  observed <- c(
    statistic = observed_statistic$statistic,
    mean = observed_statistic$mean,
    covariance = observed_statistic$covariance
  )
  all_valid <- nrow(draws) == B
  summarize <- function(component) {
    exceedances <- if (all_valid) {
      sum(draws[[component]] >= observed[[component]] - 1e-12)
    } else NA_integer_
    interval <- if (all_valid) stats::binom.test(exceedances, B)$conf.int else
      c(NA_real_, NA_real_)
    data.frame(
      component = component, observed = observed[[component]],
      valid_draws = nrow(draws), attempted_draws = attempts_used,
      failed_draws = attempts_used - nrow(draws),
      retried_draws = sum(draws$retried), exceedances = exceedances,
      p_value = if (all_valid) (1 + exceedances) / (B + 1) else NA_real_,
      p_mc_lower = interval[1L], p_mc_upper = interval[2L],
      stringsAsFactors = FALSE
    )
  }
  list(
    summary = do.call(rbind, lapply(names(observed), summarize)),
    draws = draws, attempts = attempts, all_valid = all_valid,
    max_attempts = max_attempts
  )
}

#' Compare Rademacher and full-refit parametric-bootstrap calibration
#'
#' Both calibrations use one observed constant-null fit and the same frozen
#' Cramer-von Mises statistic.  The Rademacher method perturbs fitted subject
#' influences.  The parametric method simulates Gaussian responses conditional
#' on the realized design, refits the longitudinal null in every sample, and
#' holds the fitted event-order probabilities fixed.
#'
#' @return A list containing the observed statistic, both calibration summaries
#'   and draws, fit diagnostics, and separated elapsed-time measurements.
bjm_screen_compare_calibrations <- function(
    data, analysis = c("full", "event"), B_rademacher = 999L,
    B_parametric = 199L, rademacher_seed = 1L, bootstrap_seed = 2L,
    random = c("RIS", "RI", "IND"), maxit = 300L, trim = .1,
    grid_points = 40L, multipliers = NULL, restandardize = TRUE,
    max_attempts_parametric = B_parametric + 20L) {
  if (!inherits(data, "bjm_screen_data") || length(data$markers) != 1L) {
    stop("data must be a one-marker bjm_screen_data object.", call. = FALSE)
  }
  analysis <- match.arg(analysis)
  random <- match.arg(toupper(random), c("RIS", "RI", "IND"))
  scalar_integer <- function(x) length(x) == 1L && is.finite(x) &&
    x == as.integer(x)
  if (!scalar_integer(B_rademacher) || B_rademacher < 0 ||
      !scalar_integer(B_parametric) || B_parametric < 1 ||
      !scalar_integer(maxit) || maxit < 1 ||
      !scalar_integer(max_attempts_parametric) ||
      max_attempts_parametric < B_parametric ||
      length(rademacher_seed) != 1L || length(bootstrap_seed) != 1L ||
      any(!is.finite(c(rademacher_seed, bootstrap_seed))) ||
      any(c(rademacher_seed, bootstrap_seed) < 0) ||
      !is.logical(restandardize) || length(restandardize) != 1L ||
      is.na(restandardize) || length(trim) != 1L || !is.finite(trim) ||
      trim < 0 || trim >= .5 ||
      (!is.null(grid_points) && (length(grid_points) != 1L ||
        !is.finite(grid_points) || grid_points < 5L ||
        grid_points != as.integer(grid_points)))) {
    stop("invalid calibration, optimizer, seed, or grid control.",
         call. = FALSE)
  }
  B_rademacher <- as.integer(B_rademacher)
  B_parametric <- as.integer(B_parametric)
  maxit <- as.integer(maxit)
  max_attempts_parametric <- as.integer(max_attempts_parametric)
  rademacher_seed <- as.integer(rademacher_seed)
  bootstrap_seed <- as.integer(bootstrap_seed)
  if (!is.null(grid_points)) grid_points <- as.integer(grid_points)

  prepared_analysis <- .bjm_screen_constancy_subjects(data, analysis, random)
  prepared_all <- .bjm_screen_constancy_subjects(data, "full", random)
  names(prepared_all$subjects) <- prepared_all$ids
  names(prepared_analysis$subjects) <- prepared_analysis$ids

  fit_started <- proc.time()[["elapsed"]]
  fit <- .bjm_screen_constancy_fit(
    prepared_analysis$subjects, random, maxit
  )
  fit_seconds <- proc.time()[["elapsed"]] - fit_started
  if (!isTRUE(fit$qualified)) {
    stop(sprintf(
      paste0("the observed constant %s null fit did not qualify: ",
             "convergence=%d boundary=%s score=%.3g information_rcond=%.3g ",
             "G_ratio=%.3g."),
      random, fit$convergence, fit$at_boundary, fit$standardized_score,
      fit$information_rcond, fit$random_effect_ratio
    ), call. = FALSE)
  }
  order <- .bjm_screen_constancy_order(
    prepared_analysis$subject, data$baseline, analysis
  )
  observed <- .bjm_screen_constancy_statistic(fit, order, trim, grid_points)

  rademacher_started <- proc.time()[["elapsed"]]
  rademacher <- .bjm_screen_rademacher_calibration(
    fit, observed, prepared_analysis$ids, B_rademacher,
    rademacher_seed, multipliers
  )
  rademacher_seconds <- proc.time()[["elapsed"]] - rademacher_started

  parametric_started <- proc.time()[["elapsed"]]
  parametric <- .bjm_screen_parametric_calibration(
    prepared_all$subjects, prepared_analysis$ids, fit, order, observed,
    B_parametric, bootstrap_seed, random, maxit, trim, grid_points,
    restandardize, max_attempts_parametric
  )
  parametric_seconds <- proc.time()[["elapsed"]] - parametric_started

  structure(list(
    marker = data$markers, analysis = analysis, random = random,
    observed = c(
      statistic = observed$statistic, mean = observed$mean,
      covariance = observed$covariance
    ),
    rademacher = rademacher, parametric = parametric,
    null = fit,
    timing = c(
      observed_fit_seconds = fit_seconds,
      rademacher_calibration_seconds = rademacher_seconds,
      parametric_calibration_seconds = parametric_seconds,
      rademacher_total_seconds = fit_seconds + rademacher_seconds,
      parametric_total_seconds = fit_seconds + parametric_seconds
    ),
    design = list(
      subjects = length(prepared_analysis$subjects),
      observations = sum(vapply(
        prepared_analysis$subjects, function(x) length(x$y), integer(1L)
      )),
      events = sum(prepared_analysis$subject$evt),
      B_rademacher = B_rademacher, B_parametric = B_parametric,
      max_attempts_parametric = max_attempts_parametric,
      grid_points = grid_points, maxit = maxit, trim = trim,
      conditional_on_realized_visit_survival_design = TRUE,
      event_order_probabilities_refitted = FALSE,
      longitudinal_null_refitted = TRUE,
      restandardize_each_bootstrap_sample = restandardize,
      parametric_null = "Gaussian linear mixed model"
    )
  ), class = "bjm_screen_calibration_comparison")
}
