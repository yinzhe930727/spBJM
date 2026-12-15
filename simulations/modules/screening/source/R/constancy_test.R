.bjm_screen_constancy_covariance <- function(par, random) {
  if (random == "IND") {
    se <- exp(par[1L])
    return(list(
      G = matrix(numeric(), 0L, 0L), residual = se^2, dG = list(),
      dresidual = 2 * se^2, names = "log_sd_residual",
      sd = c(residual = se), rho = NA_real_
    ))
  }
  if (random == "RI") {
    sd0 <- exp(par[1L]); se <- exp(par[2L])
    G <- matrix(sd0^2)
    return(list(
      G = G, residual = se^2, dG = list(2 * G),
      dresidual = 2 * se^2,
      names = c("log_sd_intercept", "log_sd_residual"),
      sd = c(intercept = sd0, residual = se), rho = NA_real_
    ))
  }
  l11 <- exp(par[1L]); l21 <- par[2L]; l22 <- exp(par[3L])
  se <- exp(par[4L])
  L <- matrix(c(l11, l21, 0, l22), 2L)
  G <- L %*% t(L)
  dG <- list(
    matrix(c(2 * l11^2, l11 * l21, l11 * l21, 0), 2L),
    matrix(c(0, l11, l11, 2 * l21), 2L),
    matrix(c(0, 0, 0, 2 * l22^2), 2L)
  )
  sd <- sqrt(diag(G)); rho <- G[1L, 2L] / prod(sd)
  list(
    G = G, residual = se^2, dG = dG, dresidual = 2 * se^2,
    names = c("log_cholesky_11", "cholesky_21", "log_cholesky_22",
              "log_sd_residual"),
    sd = c(intercept = sd[1L], slope = sd[2L], residual = se), rho = rho
  )
}

.bjm_screen_constancy_profile <- function(par, subjects, random, details = FALSE) {
  covariance <- .bjm_screen_constancy_covariance(par, random)
  residual_variance <- covariance$residual
  random_root <- if (nrow(covariance$G)) {
    t(chol(covariance$G))
  } else matrix(numeric(), 0L, 0L)
  k <- ncol(subjects[[1L]]$X)
  XtQX <- matrix(0, k, k); XtQy <- numeric(k)
  working <- vector("list", length(subjects))
  invalid <- function() list(nll = 1e100, gradient = rep(0, length(par)))
  for (i in seq_along(subjects)) {
    x <- subjects[[i]]
    U <- x$Z %*% random_root
    if (!ncol(U)) {
      QX <- x$X / residual_variance
      Qy <- x$y / residual_variance
      QZ <- matrix(numeric(), nrow(x$Z), 0L)
      XtQX <- XtQX + crossprod(x$X, QX)
      XtQy <- XtQy + drop(crossprod(x$X, Qy))
      working[[i]] <- list(
        QX = QX, Qy = Qy, QZ = QZ,
        H = matrix(numeric(), 0L, 0L), K = matrix(numeric(), 0L, 0L),
        trace_Q = length(x$y) / residual_variance,
        trace_Q2 = length(x$y) / residual_variance^2,
        logdet = length(x$y) * log(residual_variance)
      )
      next
    }
    UtU <- crossprod(U)
    R <- tryCatch(chol(diag(ncol(U)) + UtU / residual_variance),
                  error = function(e) NULL)
    if (is.null(R)) return(invalid())
    C <- chol2inv(R)
    apply_Q <- function(A) {
      A / residual_variance - U %*% (C %*% crossprod(U, A)) /
        residual_variance^2
    }
    QX <- apply_Q(x$X); Qy <- drop(apply_Q(x$y)); QZ <- apply_Q(x$Z)
    CU <- C %*% UtU
    trace_reduction <- sum(C * t(UtU))
    XtQX <- XtQX + crossprod(x$X, QX)
    XtQy <- XtQy + drop(crossprod(x$X, Qy))
    working[[i]] <- list(
      QX = QX, Qy = Qy, QZ = QZ,
      H = crossprod(x$Z, QZ), K = crossprod(QZ),
      trace_Q = length(x$y) / residual_variance -
        trace_reduction / residual_variance^2,
      trace_Q2 = length(x$y) / residual_variance^2 -
        2 * trace_reduction / residual_variance^3 +
        sum(CU * t(CU)) / residual_variance^4,
      logdet = length(x$y) * log(residual_variance) +
        2 * sum(log(diag(R)))
    )
  }
  beta <- tryCatch(.bjm_screen_chol_solve(XtQX, XtQy), error = function(e) NULL)
  if (is.null(beta)) return(invalid())

  nll <- 0; covariance_score <- numeric(length(par))
  if (details) {
    scores <- matrix(0, length(subjects), k + length(par))
    information <- matrix(0, k + length(par), k + length(par))
    subject_information <- vector("list", length(subjects))
  }
  for (i in seq_along(subjects)) {
    x <- subjects[[i]]; work <- working[[i]]
    residual <- x$y - drop(x$X %*% beta)
    Qr <- work$Qy - drop(work$QX %*% beta)
    nll <- nll + 0.5 * (length(residual) * log(2 * pi) +
      work$logdet + sum(residual * Qr))
    ZQr <- drop(crossprod(x$Z, Qr))
    random_score <- vapply(covariance$dG, function(D) {
      0.5 * (sum(ZQr * (D %*% ZQr)) - sum(work$H * t(D)))
    }, numeric(1L))
    residual_score <- 0.5 * covariance$dresidual *
      (sum(Qr^2) - work$trace_Q)
    score_i <- c(random_score, residual_score)
    covariance_score <- covariance_score + score_i
    if (details) {
      information_i <- matrix(0, k + length(par), k + length(par))
      scores[i, seq_len(k)] <- drop(crossprod(x$X, Qr))
      scores[i, k + seq_along(par)] <- score_i
      information_i[seq_len(k), seq_len(k)] <- crossprod(x$X, work$QX)
      q <- length(covariance$dG)
      for (a in seq_len(q)) for (b in a:q) {
        value <- 0.5 * sum((work$H %*% covariance$dG[[a]]) *
          t(work$H %*% covariance$dG[[b]]))
        information_i[k + a, k + b] <- value
        information_i[k + b, k + a] <- value
      }
      for (a in seq_len(q)) {
        value <- 0.5 * covariance$dresidual *
          sum(covariance$dG[[a]] * t(work$K))
        information_i[k + a, k + length(par)] <- value
        information_i[k + length(par), k + a] <- value
      }
      information_i[k + length(par), k + length(par)] <-
        0.5 * covariance$dresidual^2 * work$trace_Q2
      information <- information + information_i
      subject_information[[i]] <- information_i
    }
  }
  answer <- list(
    nll = nll, gradient = -covariance_score, beta = beta,
    covariance = covariance
  )
  if (details) {
    colnames(scores) <- c(colnames(subjects[[1L]]$X), covariance$names)
    dimnames(information) <- list(colnames(scores), colnames(scores))
    answer$scores <- scores
    answer$information <- information
    answer$subject_information <- lapply(subject_information, function(x) {
      dimnames(x) <- dimnames(information); x
    })
    answer$total_score <- colSums(scores)
  }
  answer
}

.bjm_screen_constancy_score_diagnostics <- function(score, information) {
  joint <- tryCatch({
    R <- chol(information)
    sqrt(sum(forwardsolve(t(R), score)^2))
  }, error = function(e) Inf)
  list(
    joint = joint,
    maximum_coordinate = max(abs(score) /
      sqrt(pmax(diag(information), 1e-12)))
  )
}

.bjm_screen_constancy_fit <- function(subjects, random, maxit = 300L,
                                start = NULL) {
  y <- unlist(lapply(subjects, `[[`, "y"), use.names = FALSE)
  time <- unlist(lapply(subjects, `[[`, "time"), use.names = FALSE)
  sy <- max(stats::sd(y), 1e-4); st <- max(stats::sd(time), 1e-2)
  ly <- log(sy); lslope <- log(sy / st)
  if (random == "IND") {
    starts <- rbind(ly + log(.85), ly + log(.7), ly)
    lower <- ly - 12
    upper <- ly + 5
  } else if (random == "RI") {
    starts <- rbind(c(ly + log(.4), ly + log(.85)),
                    c(ly + log(.7), ly + log(.7)), c(ly - 2, ly))
    lower <- c(ly - 12, ly - 12); upper <- c(ly + 5, ly + 5)
  } else {
    starts <- rbind(
      c(ly + log(.5), 0, lslope + log(.2), ly + log(.8)),
      c(ly + log(.8), 0, lslope + log(.1), ly + log(.6)),
      c(ly - 2, 0, lslope - 2, ly)
    )
    lower <- c(ly - 12, -exp(lslope + 5), lslope - 12, ly - 12)
    upper <- c(ly + 5, exp(lslope + 5), lslope + 5, ly + 5)
  }
  if (!is.null(start) && length(start) == ncol(starts) &&
      all(is.finite(start))) {
    starts <- matrix(pmin(upper, pmax(lower, start)), nrow = 1L)
  }
  starts <- unique(round(starts, 12L))
  fits <- lapply(seq_len(nrow(starts)), function(j) {
    cache <- new.env(parent = emptyenv())
    evaluate <- function(par) {
      if (is.null(cache$par) || !identical(cache$par, par)) {
        cache$par <- par
        cache$value <- .bjm_screen_constancy_profile(par, subjects, random)
      }
      cache$value
    }
    stats::nlminb(
      starts[j, ], function(x) evaluate(x)$nll,
      function(x) evaluate(x)$gradient, lower = lower, upper = upper,
      control = list(
        iter.max = maxit, eval.max = max(1000L, 5L * maxit),
        rel.tol = 1e-10, x.tol = 1e-8
      )
    )
  })
  fit <- fits[[which.min(vapply(fits, `[[`, numeric(1L), "objective"))]]
  value <- .bjm_screen_constancy_profile(fit$par, subjects, random, TRUE)
  score_residual <- function(x) .bjm_screen_constancy_score_diagnostics(
    x$total_score, x$information
  )$joint
  if (score_residual(value) > 1e-5) {
    cache <- new.env(parent = emptyenv())
    evaluate <- function(par) {
      if (is.null(cache$par) || !identical(cache$par, par)) {
        cache$par <- par
        cache$value <- .bjm_screen_constancy_profile(par, subjects, random)
      }
      cache$value
    }
    refined <- stats::nlminb(
      fit$par, function(x) evaluate(x)$nll,
      function(x) evaluate(x)$gradient, lower = lower, upper = upper,
      control = list(
        iter.max = max(1000L, maxit), eval.max = max(5000L, 5L * maxit),
        rel.tol = 1e-13, x.tol = 1e-11
      )
    )
    refined_value <- .bjm_screen_constancy_profile(
      refined$par, subjects, random, TRUE
    )
    objective_tolerance <- 1e-10 * (1 + abs(fit$objective))
    if (refined$convergence == 0L &&
        refined$objective <= fit$objective + objective_tolerance &&
        score_residual(refined_value) < score_residual(value)) {
      fit <- refined
      value <- refined_value
    }
  }
  scoring_refined <- FALSE
  scoring_iterations <- 0L
  if (score_residual(value) > 1e-5) {
    # PORT can declare convergence before the likelihood score is sufficiently
    # small on some BLAS/LAPACK builds.  Refine only the profiled covariance
    # parameters with their expected-information block, accepting a step only
    # when it does not increase the profiled negative log likelihood.
    scoring_par <- fit$par
    scoring_value <- value
    k <- ncol(subjects[[1L]]$X)
    covariance_index <- k + seq_along(scoring_par)
    for (iteration in seq_len(50L)) {
      score <- scoring_value$total_score[covariance_index]
      information <- scoring_value$information[
        covariance_index, covariance_index, drop = FALSE
      ]
      direction <- tryCatch(
        drop(solve(information, score)),
        error = function(e) rep(NA_real_, length(scoring_par))
      )
      if (any(!is.finite(direction))) break
      accepted <- FALSE
      accepted_step <- 0
      for (step in 2^-(0:24)) {
        proposal <- pmin(upper, pmax(lower, scoring_par + step * direction))
        proposed <- .bjm_screen_constancy_profile(
          proposal, subjects, random, TRUE
        )
        if (is.finite(proposed$nll) &&
            proposed$nll <= scoring_value$nll + 1e-12) {
          scoring_par <- proposal
          scoring_value <- proposed
          accepted <- TRUE
          accepted_step <- step
          break
        }
      }
      if (!accepted) break
      scoring_iterations <- iteration
      if (score_residual(scoring_value) <= 1e-7 ||
          max(abs(accepted_step * direction)) < 1e-12) break
    }
    objective_tolerance <- 1e-10 * (1 + abs(fit$objective))
    if (scoring_value$nll <= fit$objective + objective_tolerance &&
        score_residual(scoring_value) < score_residual(value)) {
      fit$par <- scoring_par
      fit$objective <- scoring_value$nll
      fit$convergence <- 0L
      fit$message <- paste(
        fit$message,
        sprintf("expected-information score refinement (%d iterations)",
                scoring_iterations)
      )
      value <- scoring_value
      scoring_refined <- TRUE
    }
  }
  eigen_information <- tryCatch(
    eigen(value$information, symmetric = TRUE, only.values = TRUE)$values,
    error = function(e) NA_real_
  )
  eigen_G <- if (nrow(value$covariance$G)) {
    eigen(value$covariance$G, symmetric = TRUE, only.values = TRUE)$values
  } else 1
  score_diagnostics <- .bjm_screen_constancy_score_diagnostics(
    value$total_score, value$information
  )
  standardized_score <- score_diagnostics$joint
  at_boundary <- any(fit$par - lower < 1e-5 | upper - fit$par < 1e-5)
  information_ratio <- min(eigen_information) /
    max(abs(eigen_information), 1)
  information_rcond <- tryCatch(rcond(value$information),
                                error = function(e) 0)
  minimum_rcond <- sqrt(sqrt(.Machine$double.eps))
  random_effect_ratio <- if (random == "IND") 1 else min(eigen_G) / max(eigen_G)
  c(value, list(
    par = fit$par, loglik = -value$nll, convergence = fit$convergence,
    message = fit$message, standardized_score = standardized_score,
    maximum_coordinate_score = score_diagnostics$maximum_coordinate,
    information_ratio = information_ratio,
    information_rcond = information_rcond, minimum_rcond = minimum_rcond,
    random_effect_ratio = random_effect_ratio, at_boundary = at_boundary,
    optimizer_refinement = if (scoring_refined) {
      "expected_information_scoring_v1"
    } else "none",
    optimizer_refinement_iterations = scoring_iterations,
    qualified = fit$convergence == 0L && !at_boundary &&
      is.finite(value$nll) && standardized_score < 1e-4 &&
      is.finite(information_rcond) && information_rcond >= minimum_rcond &&
      random_effect_ratio > 1e-8
  ))
}

.bjm_screen_constancy_subjects <- function(data, analysis, random) {
  long <- as.data.frame(data$data)
  ids <- unique(as.character(long$subject_id))
  first <- match(ids, as.character(long$subject_id))
  subject <- long[first, c("subject_id", "fup_time", "evt", data$baseline),
                  drop = FALSE]
  if (analysis == "event") {
    subject <- subject[subject$evt == 1L, , drop = FALSE]
    ids <- as.character(subject$subject_id)
    long <- long[as.character(long$subject_id) %in% ids, , drop = FALSE]
  }
  if (nrow(subject) < 20L) stop("fewer than 20 subjects are analyzable.",
                                call. = FALSE)
  index <- split(seq_len(nrow(long)), factor(as.character(long$subject_id),
    levels = ids))
  labels <- c("(Intercept)", "measurement_time", data$recipe$baseline_labels)
  subjects <- lapply(index, function(ix) {
    X <- cbind(1, long$time[ix])
    if (length(data$baseline)) {
      X <- cbind(X, as.matrix(long[ix, data$baseline, drop = FALSE]))
    }
    colnames(X) <- labels
    time <- long$time[ix]
    list(
      y = long$y[ix], X = X,
      Z = if (random == "IND") {
        matrix(numeric(), length(ix), 0L)
      } else if (random == "RI") matrix(1, length(ix), 1L) else cbind(1, time),
      time = time
    )
  })
  list(subjects = subjects, subject = subject, ids = ids)
}

.bjm_screen_constancy_order <- function(subject, baseline, analysis) {
  event_time <- subject$fup_time; event <- subject$evt == 1L
  time_grid <- sort(unique(event_time[event]))
  if (length(time_grid) < 2L) {
    stop("at least two distinct event times are needed.", call. = FALSE)
  }
  q_time <- matrix(0, nrow(subject), length(time_grid))
  q_time[event, ] <- outer(event_time[event], time_grid, `<=`)
  survival_fit <- NULL; warnings <- character()
  if (analysis == "full" && any(!event)) {
    survival_fit <- withCallingHandlers(
      bjm_screen_fit_survival(subject, baseline),
      warning = function(w) {
        warnings <<- c(warnings, conditionMessage(w)); invokeRestart("muffleWarning")
      }
    )
    if (any(!is.finite(stats::coef(survival_fit)))) {
      stop("the event-time model has non-finite coefficients.", call. = FALSE)
    }
    hazard <- survival::basehaz(survival_fit, centered = FALSE)
    H <- function(x) {
      j <- findInterval(x, hazard$time); out <- numeric(length(x))
      out[j > 0L] <- hazard$hazard[j[j > 0L]]; out
    }
    Hgrid <- H(time_grid)
    lp <- stats::predict(survival_fit, subject, type = "lp", reference = "zero")
    for (i in which(!event)) {
      after <- time_grid > event_time[i]
      q_time[i, after] <- 1 - exp(
        -pmax(Hgrid[after] - H(event_time[i]), 0) *
        exp(pmin(30, pmax(-30, lp[i]))))
    }
  }
  if (any(q_time < -1e-10 | q_time > 1 + 1e-10) ||
      any(t(apply(q_time, 1L, diff)) < -1e-10)) {
    stop("the conditional event-time probabilities are invalid.", call. = FALSE)
  }

  # The full-grid integral is a grouped Lebesgue--Stieltjes sum.  Each
  # distinct event time contributes exactly one right-continuous, post-jump
  # process value and the full jump of the empirical/expected CDF.  In
  # particular, tied failures are not expanded into an arbitrary within-tie
  # ordering.
  tie_count <- tabulate(match(event_time[event], time_grid), length(time_grid))
  q <- q_time
  grid <- time_grid
  tie_rank <- rep(NA_integer_, length(time_grid))
  tie_size <- tie_count
  F <- colMeans(q); increment <- c(F[1L], diff(F))
  if (any(increment < -1e-10) || F[length(F)] > 1 + 1e-10) {
    stop("the estimated event-time distribution is not monotone.", call. = FALSE)
  }
  increment <- pmax(increment, 0)
  tail_probability <- max(0, 1 - F[length(F)])
  if (tail_probability > 0) {
    q <- cbind(q, 1)
    grid <- c(grid, Inf); F <- c(F, 1)
    increment <- c(increment, tail_probability)
    tie_rank <- c(tie_rank, NA_integer_)
    tie_size <- c(tie_size, NA_integer_)
  }
  keep <- increment > 0
  list(
    q = q[, keep, drop = FALSE], grid = grid[keep], F = F[keep],
    increment = increment[keep], tail_probability = tail_probability,
    tie_rank = tie_rank[keep], tie_size = tie_size[keep],
    survival = survival_fit, warnings = unique(warnings)
  )
}

.bjm_screen_constancy_grid <- function(order, points = NULL) {
  if (is.null(points)) return(order)
  probability <- (seq_len(points) - .5) / points
  index <- vapply(probability, function(x) {
    hit <- which(order$F >= x)
    if (length(hit)) hit[1L] else length(order$F)
  }, integer(1L))
  selected <- unique(index)
  weight <- tabulate(match(index, selected), length(selected)) / points
  list(
    q = order$q[, selected, drop = FALSE], grid = order$grid[selected],
    F = order$F[selected], increment = weight,
    tie_rank = order$tie_rank[selected], tie_size = order$tie_size[selected],
    tail_probability = order$tail_probability,
    survival = order$survival, warnings = order$warnings
  )
}

.bjm_screen_constancy_score_block <- function(cumulative, weight, information) {
  information_rcond <- tryCatch(rcond(information), error = function(e) 0)
  if (!is.finite(information_rcond) || information_rcond < 1e-10) {
    stop("the expected information is numerically singular.", call. = FALSE)
  }
  R <- chol(information)
  whitened <- t(forwardsolve(t(R), t(cumulative)))
  path <- rowSums(whitened^2)
  list(
    statistic = sum(weight * path), path = path,
    information = information, information_rcond = information_rcond,
    root = R
  )
}

.bjm_screen_constancy_statistic <- function(
    fit, order, trim = .1, grid_points = NULL) {
  grid <- .bjm_screen_constancy_grid(order, grid_points)
  cumulative <- t(grid$q) %*% fit$scores
  k <- length(fit$beta)
  mean_index <- seq_len(k)
  covariance_index <- k + seq_along(fit$par)
  overall <- .bjm_screen_constancy_score_block(
    cumulative, grid$increment, fit$information
  )
  mean <- .bjm_screen_constancy_score_block(
    cumulative[, mean_index, drop = FALSE], grid$increment,
    fit$information[mean_index, mean_index, drop = FALSE]
  )
  covariance <- .bjm_screen_constancy_score_block(
    cumulative[, covariance_index, drop = FALSE], grid$increment,
    fit$information[covariance_index, covariance_index, drop = FALSE]
  )
  path <- overall$path
  use <- grid$F >= trim & grid$F <= 1 - trim
  maxlm <- if (any(use)) max(path[use] /
    pmax(grid$F[use] * (1 - grid$F[use]), 1e-8)) else NA_real_
  list(
    statistic = overall$statistic,
    mean = mean$statistic, covariance = covariance$statistic,
    maxlm = maxlm, grid = grid,
    blocks = list(overall = overall, mean = mean, covariance = covariance),
    process = data.frame(
      event_time = grid$grid, event_cdf = grid$F,
      terminal = is.infinite(grid$grid),
      tie_rank = grid$tie_rank, tie_size = grid$tie_size,
      integration_weight = grid$increment, score = path,
      mean_score = mean$path, covariance_score = covariance$path
    )
  )
}

.bjm_screen_constancy_weighted_tail <- function(statistic, weights) {
  if (!length(weights) || any(!is.finite(weights)) || any(weights <= 0) ||
      !is.finite(statistic) || statistic < 0) {
    stop("invalid weighted-chi-square calculation.", call. = FALSE)
  }
  davies <- tryCatch(
    suppressWarnings(CompQuadForm::davies(
      statistic, weights, lim = 1000000L, acc = 1e-8
    )), error = base::identity
  )
  imhof <- tryCatch(
    suppressWarnings(CompQuadForm::imhof(
      statistic, weights, epsabs = 1e-8, epsrel = 1e-8, limit = 100000L
    )), error = base::identity
  )
  if (inherits(davies, "error") || inherits(imhof, "error") ||
      !identical(davies$ifault, 0L) || !is.finite(davies$Qq) ||
      !is.finite(imhof$Qq)) {
    stop("Davies or Imhof evaluation failed.", call. = FALSE)
  }
  p_davies <- pmin(1, pmax(0, davies$Qq))
  p_imhof <- pmin(1, pmax(0, imhof$Qq))
  tolerance <- max(1e-6, 1e-3 * max(p_davies, p_imhof))
  if (abs(p_davies - p_imhof) > tolerance) {
    stop("Davies and Imhof tail probabilities disagree.", call. = FALSE)
  }
  resolution <- max(1e-8, imhof$abserr)
  below_resolution <- max(p_davies, p_imhof) <= resolution
  p_value <- if (below_resolution) resolution else p_davies
  list(
    p_value = p_value,
    p_label = if (below_resolution) paste0(
      "below numerical resolution (~", format(resolution, digits = 3), ")"
    ) else format(p_value, digits = 7),
    below_numerical_resolution = below_resolution,
    numerical_resolution = resolution,
    p_davies = if (below_resolution) NA_real_ else p_davies,
    p_imhof = if (below_resolution) NA_real_ else p_imhof,
    raw_p_davies = p_davies, raw_p_imhof = p_imhof,
    agreement = abs(p_davies - p_imhof), imhof_error = imhof$abserr
  )
}

.bjm_screen_constancy_influence_block <- function(fit, statistic, index, component) {
  grid <- statistic$grid
  q <- grid$q
  scores <- fit$scores[, index, drop = FALSE]
  information <- fit$information[index, index, drop = FALSE]
  information_rcond <- rcond(information)
  if (!is.finite(information_rcond) || information_rcond < 1e-10) {
    stop("the estimating-equation bread is numerically singular.",
         call. = FALSE)
  }
  subject_information <- lapply(fit$subject_information, function(x) {
    x[index, index, drop = FALSE]
  })
  L <- vector("list", ncol(q)); gamma_ratio <- numeric(ncol(q))
  for (r in seq_len(ncol(q))) {
    information_q <- Reduce(`+`, Map(
      function(a, x) a * x, q[, r], subject_information
    ))
    projection <- t(.bjm_screen_chol_solve(information, t(information_q)))
    influence <- sweep(scores, 1L, q[, r], "*") -
      scores %*% t(projection)
    standardized <- t(forwardsolve(
      t(statistic$blocks[[component]]$root), t(influence)
    ))
    L[[r]] <- sqrt(grid$increment[r]) * standardized
    gamma_ratio[r] <- sqrt(sum(information_q^2)) /
      max(sqrt(sum(information^2)), 1e-12)
  }
  list(
    L = do.call(cbind, L), information_rcond = information_rcond,
    maximum_projection_ratio = max(gamma_ratio),
    projection_ratio = gamma_ratio
  )
}

.bjm_screen_constancy_reference_from_L <- function(L, statistic, subject_ids) {
  observed <- sum(colSums(L)^2)
  numerical_score_difference <- observed - statistic
  singular_values <- svd(L, nu = 0L, nv = 0L)$d
  eigenvalues <- singular_values^2
  eigen_scale <- max(eigenvalues)
  retained <- eigenvalues >= 1e-8 * eigen_scale & eigenvalues > 0
  discarded_trace <- sum(eigenvalues[!retained])
  weights <- eigenvalues[retained]
  if (!length(weights)) stop("the analytical reference has zero rank.",
                             call. = FALSE)
  tail_error <- ""
  tail <- tryCatch(
    .bjm_screen_constancy_weighted_tail(statistic, weights),
    error = function(e) {
      tail_error <<- conditionMessage(e)
      list(
        p_value = NA_real_, p_label = "unevaluable",
        below_numerical_resolution = NA,
        numerical_resolution = NA_real_, p_davies = NA_real_,
        p_imhof = NA_real_, raw_p_davies = NA_real_,
        raw_p_imhof = NA_real_, agreement = NA_real_,
        imhof_error = NA_real_
      )
    }
  )
  energy <- rowSums(L^2)
  energy_share <- energy / sum(energy)
  worst <- which.max(energy_share)
  c(tail, list(
    weights = weights, eigenvalue_count = length(weights),
    trace = sum(eigenvalues), maximum_eigenvalue = max(weights),
    discarded_trace = discarded_trace, subject_energy_share = energy_share,
    maximum_leverage = energy_share[worst],
    maximum_leverage_subject = worst,
    top_leverage_subjects = head(order(energy_share, decreasing = TRUE), 5L),
    maximum_leverage_id = subject_ids[worst],
    top_leverage_ids = subject_ids[head(order(
      energy_share, decreasing = TRUE
    ), 5L)],
    high_leverage = energy_share[worst] > .1,
    severe_leverage = energy_share[worst] > .2,
    influence_statistic = observed,
    numerical_score_difference = numerical_score_difference,
    evaluable = !nzchar(tail_error), error = tail_error
  ))
}

.bjm_screen_constancy_reference <- function(fit, statistic, subject_ids) {
  k <- length(fit$beta)
  index <- list(
    overall = seq_len(ncol(fit$scores)), mean = seq_len(k),
    covariance = k + seq_along(fit$par)
  )
  influence <- lapply(names(index), function(component) {
    .bjm_screen_constancy_influence_block(
      fit, statistic, index[[component]], component
    )
  })
  names(influence) <- names(index)
  observed <- c(
    overall = statistic$statistic, mean = statistic$mean,
    covariance = statistic$covariance
  )
  value <- lapply(names(index), function(component) {
    .bjm_screen_constancy_reference_from_L(
      influence[[component]]$L, observed[[component]], subject_ids
    )
  })
  names(value) <- names(index)
  table <- do.call(rbind, lapply(names(value), function(component) {
    x <- value[[component]]
    field <- function(name, default) {
      answer <- x[[name]]
      if (is.null(answer) || !length(answer)) default else answer[1L]
    }
    data.frame(
      component = component, evaluable = isTRUE(x$evaluable),
      p_value = field("p_value", NA_real_),
      p_label = field("p_label", NA_character_),
      below_numerical_resolution = field(
        "below_numerical_resolution", NA
      ),
      numerical_resolution = field("numerical_resolution", NA_real_),
      p_davies = field("p_davies", NA_real_),
      p_imhof = field("p_imhof", NA_real_),
      eigenvalue_count = field("eigenvalue_count", NA_integer_),
      eigenvalue_trace = field("trace", NA_real_),
      maximum_eigenvalue = field("maximum_eigenvalue", NA_real_),
      discarded_trace = field("discarded_trace", NA_real_),
      maximum_leverage = field("maximum_leverage", NA_real_),
      high_leverage = field("high_leverage", NA),
      severe_leverage = field("severe_leverage", NA),
      null_energy = field("trace", NA_real_),
      error = if (isTRUE(x$evaluable)) "" else
        field("error", "analytical reference failed."),
      row.names = NULL
    )
  }))
  list(
    table = table, components = value,
    multiplier_matrix = list(
      overall = influence$overall$L, mean = influence$mean$L,
      covariance = influence$covariance$L
    ),
    diagnostics = lapply(influence, function(x) x[setdiff(
      names(x), "L"
    )]),
    method = paste(
      "conditional Gaussian-multiplier weighted-chi-square reference",
      "for the expected-information score process"
    ),
    role = paste(
      "secondary analytical p-value; Davies and Imhof evaluate the exact",
      "conditional Gaussian-multiplier quadratic form, pending promotion",
      "by the prespecified calibration simulation"
    )
  )
}

#' Test constancy of one longitudinal marker over event time
#'
#' Fits a constant Gaussian linear mixed model and accumulates its jointly
#' stacked subject scores in event-time order. For complete cases, the default
#' statistic is a frozen 40-midpoint approximation to the full-grid
#' Cramer-von Mises statistic of Wang et al. (2021), standardized once by the
#' joint expected information. The `"full"` analysis
#' is a project-specific conditional-expected-process extension: an unobserved
#' event indicator is replaced by its conditional probability from a Cox
#' working model. No event-time curve or smoothing parameter is fitted.
#'
#' @details Let `s_i` be the subject's stacked Gaussian likelihood scores under
#'   the constant null, `A = sum_i A_i` the total expected information, and
#'   `q_i(u)` either `I(U_i <= u)` or its conditional expectation for a
#'   censored event time. The raw process is
#'   `B(u) = A^(-1/2) sum_i q_i(u) s_i`. The full statistic integrates
#'   `||B(u)||^2` over every jump of the empirical or conditional-expected
#'   event-time distribution. A positive integer `grid_points` requests the
#'   sole approximation: equal-weight midpoint quantiles of that same process.
#'
#'   Estimating the constant-null parameters contributes the first-order
#'   subject influence
#'   `q_i(u) s_i - s_i' A^(-1) A_q(u)`, where
#'   `A_q(u) = sum_i q_i(u) A_i` (written here in row-score notation).
#'   Subject-level Rademacher multipliers of these fitted influences provide the
#'   primary calibration. Under the null, correctly specified independent
#'   censoring and Cox working models make estimation of `q_i(u)` first-order
#'   orthogonal because the longitudinal score has conditional mean zero; the
#'   full-data result is nevertheless reported as conditional on fitted `q`.
#'
#'   The secondary analytical reference uses the eigenvalues of the integrated
#'   empirical influence covariance. Conditional on that covariance, the
#'   Gaussian-multiplier quadratic form is exactly a weighted sum of independent
#'   chi-squared variables with one degree of freedom; Davies and Imhof methods
#'   evaluate its tail. This is not an exact finite-sample distribution for the
#'   observed statistic. Failure of this secondary tail calculation is reported
#'   but does not invalidate a primary multiplier result when `B > 0`.
#'
#'   The null concerns conditional mean and covariance constancy within the
#'   selected RI or RIS moment span. It does not test full conditional
#'   independence or constancy of higher moments. The covariance-score limit
#'   requires finite fourth moments, independent subjects, a correctly specified
#'   null mean/covariance design, and the stated observation/censoring assumptions.
#'
#' @param data A one-marker `bjm_screen_data` object from [bjm_screen_prepare()].
#' @param analysis Use all subjects with conditional event-time probabilities
#'   (`"full"`) or subjects with observed events only (`"event"`).
#' @param B Number of Rademacher multiplier draws. Use at least 9999 for final
#'   inference; zero skips multipliers and uses the secondary analytical
#'   reference as a fallback.
#' @param seed Multiplier seed.
#' @param random Constant-null random-effect structure: `"RIS"`, `"RI"`, or
#'   the explicitly declared independence fallback `"IND"`.
#' @param maxit Maximum optimizer iterations per null fit.
#' @param trim Fraction trimmed from each end for the secondary maxLM statistic.
#' @param grid_points Number of midpoint quantiles used for the event-time
#'   integral. The frozen default is 40. `NULL` uses every
#'   event-time-distribution jump as a full-grid sensitivity.
#'
#' @references
#' Wang T, Merkle EC, Anguera JA, Turner BM (2021). Score-based tests for
#' detecting heterogeneity in linear mixed models. *Behavior Research Methods*,
#' 53, 216-231.
#'
#' Zeileis A, Hornik K (2007). Generalized M-fluctuation tests for parameter
#' instability. *Statistica Neerlandica*, 61, 488-508.
#' \doi{10.1111/j.1467-9574.2007.00371.x}
#'
#' Prentice RL, Zhao LP (1991). Estimating equations for parameters in means
#' and covariances of multivariate discrete and continuous responses.
#' *Biometrics*, 47, 825-839. \doi{10.2307/2532642}
#'
#' Nyblom J (1989). Testing for the constancy of parameters over time.
#' *Journal of the American Statistical Association*, 84, 223-230.
#' \doi{10.1080/01621459.1989.10478759}
#'
#' Kosorok MR (2003). Bootstraps of sums of independent but not identically
#' distributed stochastic processes. *Journal of Multivariate Analysis*, 84,
#' 299-318. \doi{10.1016/S0047-259X(02)00040-4}
#'
#' @return An `bjm_screen_marker_test` with a primary Rademacher multiplier p-value,
#'   a secondary Davies/Imhof analytical p-value, process diagnostics, and raw
#'   and null-energy-centered integrated score-drift indices. The indices are
#'   model-based departure magnitudes, not clinical effects, prediction gains,
#'   or Kullback-Leibler divergences.
#' @export
bjm_screen_test_marker <- function(
    data, analysis = c("full", "event"), B = 999L, seed = 1L,
    random = c("RIS", "RI", "IND"), maxit = 300L, trim = .1,
    grid_points = 40L, multipliers = NULL) {
  if (!inherits(data, "bjm_screen_data") || length(data$markers) != 1L) {
    stop("data must be a one-marker bjm_screen_data object.", call. = FALSE)
  }
  if (!isTRUE(data$outcome_observed)) {
    stop("event and censoring outcomes are required.", call. = FALSE)
  }
  analysis <- match.arg(analysis)
  random <- match.arg(toupper(random), c("RIS", "RI", "IND"))
  if (length(B) != 1L || !is.finite(B) || B < 0 || B != as.integer(B) ||
      length(seed) != 1L || !is.finite(seed) || seed < 0 ||
      length(maxit) != 1L || !is.finite(maxit) || maxit < 1 ||
      length(trim) != 1L || !is.finite(trim) || trim < 0 || trim >= .5 ||
      (!is.null(grid_points) && (length(grid_points) != 1L ||
        !is.finite(grid_points) || grid_points < 5L ||
        grid_points != as.integer(grid_points)))) {
    stop("invalid multiplier, optimizer, or trimming control.", call. = FALSE)
  }
  B <- as.integer(B); seed <- as.integer(seed); maxit <- as.integer(maxit)
  if (!is.null(grid_points)) grid_points <- as.integer(grid_points)
  prepared <- .bjm_screen_constancy_subjects(data, analysis, random)
  if (!is.null(multipliers)) {
    if (!is.matrix(multipliers) || ncol(multipliers) != B ||
        any(!is.finite(multipliers)) || any(!multipliers %in% c(-1, 1))) {
      stop("multipliers must be a finite +/-1 matrix with B columns.",
           call. = FALSE)
    }
    if (!is.null(rownames(multipliers))) {
      index <- match(prepared$ids, rownames(multipliers))
      if (anyNA(index)) {
        stop("named multipliers do not cover every analyzed subject.",
             call. = FALSE)
      }
      multipliers <- multipliers[index, , drop = FALSE]
    } else if (nrow(multipliers) != length(prepared$ids)) {
      stop("unnamed multipliers must have one row per analyzed subject.",
           call. = FALSE)
    }
  }
  fit <- .bjm_screen_constancy_fit(prepared$subjects, random, maxit)
  if (!isTRUE(fit$qualified)) {
    stop(sprintf(
      paste0(
        "the constant %s null fit did not qualify: convergence=%d, ",
        "boundary=%s, standardized_score=%.3g, information_rcond=%.3g ",
        "(minimum %.3g), G_ratio=%.3g; try random = 'RI'."
      ), random, fit$convergence, fit$at_boundary, fit$standardized_score,
      fit$information_rcond, fit$minimum_rcond, fit$random_effect_ratio
    ), call. = FALSE)
  }
  order <- .bjm_screen_constancy_order(prepared$subject, data$baseline, analysis)
  observed <- .bjm_screen_constancy_statistic(
    fit, order, trim, grid_points
  )
  reference <- .bjm_screen_constancy_reference(fit, observed, prepared$ids)
  set.seed(seed)
  draws <- data.frame(
    replicate = seq_len(B), valid = rep(TRUE, B), retried = rep(FALSE, B),
    statistic = numeric(B), mean = numeric(B), covariance = numeric(B),
    error = rep("", B)
  )
  if (B) {
    chunk <- split(seq_len(B), ceiling(seq_len(B) / 1000L))
    for (ix in chunk) {
      multiplier <- if (is.null(multipliers)) {
        matrix(
          sample(c(-1, 1), length(prepared$ids) * length(ix), TRUE),
          length(prepared$ids), length(ix)
        )
      } else multipliers[, ix, drop = FALSE]
      mean_process <- crossprod(
        reference$multiplier_matrix$mean, multiplier
      )
      covariance_process <- crossprod(
        reference$multiplier_matrix$covariance, multiplier
      )
      draws$mean[ix] <- colSums(mean_process^2)
      draws$covariance[ix] <- colSums(covariance_process^2)
      draws$statistic[ix] <- draws$mean[ix] + draws$covariance[ix]
    }
  }
  observed_statistic <- c(overall = observed$statistic, mean = observed$mean,
                          covariance = observed$covariance)
  multiplier_summary <- lapply(names(observed_statistic), function(component) {
    value <- if (component == "overall") "statistic" else component
    exceedances <- if (B) sum(draws[[value]] >=
      observed_statistic[[component]] - 1e-12) else NA_integer_
    interval <- if (B) stats::binom.test(exceedances, B)$conf.int else
      c(NA_real_, NA_real_)
    data.frame(
      component = component, exceedances = exceedances,
      p_value = if (B) (1 + exceedances) / (B + 1) else NA_real_,
      p_mc_lower = interval[1L], p_mc_upper = interval[2L],
      row.names = NULL
    )
  })
  multiplier_summary <- do.call(rbind, multiplier_summary)
  reference$multiplier_matrix <- NULL
  n <- length(prepared$subjects)
  match_reference <- match(names(observed_statistic), reference$table$component)
  null_energy <- reference$table$null_energy[match_reference]
  effect <- data.frame(
    component = names(observed_statistic), statistic = observed_statistic,
    null_energy_centered_integrated_score_drift =
      sqrt(pmax(observed_statistic - null_energy, 0) / n),
    null_energy_centered_integrated_score_drift_squared =
      pmax(observed_statistic - null_energy, 0) / n,
    integrated_score_drift = sqrt(observed_statistic / n),
    integrated_score_drift_squared = observed_statistic / n,
    reference_null_energy = null_energy / n,
    row.names = NULL
  )
  effect$analytical_p_value <- reference$table$p_value[match_reference]
  effect$analytical_p_label <- reference$table$p_label[match_reference]
  effect$analytical_evaluable <- reference$table$evaluable[match_reference]
  effect$multiplier_p_value <- multiplier_summary$p_value[
    match(effect$component, multiplier_summary$component)
  ]
  visits <- vapply(prepared$subjects, function(x) length(x$y), integer(1L))
  analytical <- reference$table[reference$table$component == "overall", ]
  multiplier <- multiplier_summary[
    multiplier_summary$component == "overall", , drop = FALSE
  ]
  structure(list(
    marker = data$markers,
    test = data.frame(
      analysis = analysis, random = random, subjects = n,
      events = sum(prepared$subject$evt),
      censored = sum(prepared$subject$evt == 0L), observations = sum(visits),
      median_visits = stats::median(visits), q1_visits = unname(stats::quantile(
        visits, .25)), q3_visits = unname(stats::quantile(visits, .75)),
      one_visit_fraction = mean(visits == 1L),
      measurement_time_min = min(unlist(lapply(prepared$subjects, `[[`,
                                              "time"))),
      measurement_time_max = max(unlist(lapply(prepared$subjects, `[[`,
                                              "time"))),
      statistic = observed$statistic,
      mean_statistic = observed$mean,
      covariance_statistic = observed$covariance,
      maxlm = observed$maxlm,
      grid = if (is.null(grid_points)) "full" else "midpoint",
      grid_points = if (is.null(grid_points)) NA_integer_ else grid_points,
      grid_points_retained = nrow(observed$process),
      multiplier_B = B,
      p_value = if (B) multiplier$p_value else analytical$p_value,
      primary_calibration = if (B) "Rademacher multiplier" else
        "analytical fallback",
      multiplier_p_value = multiplier$p_value,
      p_mc_lower = multiplier$p_mc_lower,
      p_mc_upper = multiplier$p_mc_upper,
      evaluable = B > 0L || analytical$evaluable,
      multiplier_evaluable = B > 0L,
      analytical_p_value = analytical$p_value,
      analytical_p_label = analytical$p_label,
      analytical_evaluable = analytical$evaluable,
      analytical_below_numerical_resolution =
        analytical$below_numerical_resolution,
      maximum_subject_leverage = analytical$maximum_leverage,
      high_leverage_caution = analytical$high_leverage,
      severe_leverage_caution = analytical$severe_leverage
    ),
    effect = effect, process = observed$process, multiplier_draws = draws,
    multiplier = multiplier_summary,
    reference = reference, null = fit,
    event_time = order[c("tail_probability", "warnings")],
    settings = list(
      analysis = analysis, random = random, B = B, seed = seed,
      maxit = maxit, trim = trim, grid_points = grid_points,
      supplied_multipliers = !is.null(multipliers),
      multiplier = paste(
        "conditional fixed-influence Rademacher multiplier;",
        "the Cox working model is not refitted"
      ),
      analytical = reference$method,
      analytical_role = reference$role,
      moment_equations = paste(
        "joint Gaussian linear-mixed-model likelihood scores with one",
        "expected-information standardization; no bounded residual scores"
      ),
      conditional_on_fitted_q = analysis == "full",
      lts = FALSE, event_time_spline = FALSE
    )
  ), class = "bjm_screen_marker_test")
}

#' @export
print.bjm_screen_marker_test <- function(x, ...) {
  overall <- x$effect[x$effect$component == "overall", ]
  cat("<bjm_screen_marker_test>", x$marker, "\n")
  cat(" ", x$test$analysis, x$test$random, "CvM:",
      signif(x$test$statistic, 6), " Rademacher p:",
      signif(x$test$multiplier_p_value, 4), "\n")
  cat("  secondary analytical p:",
      x$test$analytical_p_label,
      if (!isTRUE(x$test$analytical_evaluable)) "(unevaluable)" else "", "\n")
  cat("  null-energy-centered integrated score drift:",
      signif(overall$null_energy_centered_integrated_score_drift, 6), "\n")
  invisible(x)
}
