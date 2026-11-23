.sbjm_constancy_covariance <- function(par, random) {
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

.sbjm_constancy_evaluate <- function(par, subjects, random, beta, details = FALSE) {
  covariance <- .sbjm_constancy_covariance(par, random)
  residual_variance <- covariance$residual
  random_root <- t(chol(covariance$G))
  derivative_transpose <- lapply(covariance$dG, t)
  random_identity <- diag(ncol(random_root))
  k <- ncol(subjects[[1L]]$X)
  working <- vector("list", length(subjects))
  invalid <- function() list(nll = 1e100, gradient = rep(0, length(par)))
  for (i in seq_along(subjects)) {
    x <- subjects[[i]]
    U <- x$Z %*% random_root
    UtU <- crossprod(U)
    R <- tryCatch(chol(random_identity + UtU / residual_variance),
                  error = function(e) NULL)
    if (is.null(R)) return(invalid())
    C <- chol2inv(R)
    apply_Q <- function(A) {
      A / residual_variance - U %*% (C %*% crossprod(U, A)) /
        residual_variance^2
    }
    QX <- apply_Q(x$X); Qy <- drop(apply_Q(x$y)); QZ <- apply_Q(x$Z)
    trace_reduction <- sum(C * t(UtU))
    normal_i <- crossprod(x$X, QX)
    working[[i]] <- list(
      QX = QX, Qy = Qy,
      H = crossprod(x$Z, QZ),
      trace_Q = length(x$y) / residual_variance -
        trace_reduction / residual_variance^2,
      logdet = length(x$y) * log(residual_variance) +
        2 * sum(log(diag(R)))
    )
    if (details) {
      working[[i]]$normal <- normal_i
      CU <- C %*% UtU
      working[[i]]$K <- crossprod(QZ)
      working[[i]]$trace_Q2 <- length(x$y) / residual_variance^2 -
        2 * trace_reduction / residual_variance^3 +
        sum(CU * t(CU)) / residual_variance^4
    }
  }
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
    random_score <- vapply(seq_along(covariance$dG), function(a) {
      0.5 * (sum(ZQr * (covariance$dG[[a]] %*% ZQr)) -
        sum(work$H * derivative_transpose[[a]]))
    }, numeric(1L))
    residual_score <- 0.5 * covariance$dresidual *
      (sum(Qr^2) - work$trace_Q)
    score_i <- c(random_score, residual_score)
    covariance_score <- covariance_score + score_i
    if (details) {
      information_i <- matrix(0, k + length(par), k + length(par))
      scores[i, seq_len(k)] <- drop(crossprod(x$X, Qr))
      scores[i, k + seq_along(par)] <- score_i
      information_i[seq_len(k), seq_len(k)] <- work$normal
      q <- length(covariance$dG)
      HD <- lapply(covariance$dG, function(D) work$H %*% D)
      HDt <- lapply(HD, t)
      for (a in seq_len(q)) for (b in a:q) {
        value <- 0.5 * sum(HD[[a]] * HDt[[b]])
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

.sbjm_constancy_score_diagnostics <- function(score, information) {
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

.sbjm_constancy_finalize <- function(value, fit, lower, upper,
    score_tol = 1e-4) {
  eigen_information <- tryCatch(
    eigen(value$information, symmetric = TRUE, only.values = TRUE)$values,
    error = function(e) NA_real_
  )
  eigen_G <- eigen(value$covariance$G, symmetric = TRUE,
                   only.values = TRUE)$values
  score_diagnostics <- .sbjm_constancy_score_diagnostics(
    value$total_score, value$information
  )
  standardized_score <- score_diagnostics$joint
  at_boundary <- any(fit$par - lower < 1e-5 | upper - fit$par < 1e-5)
  information_ratio <- min(eigen_information) /
    max(abs(eigen_information), 1)
  information_rcond <- tryCatch(rcond(value$information),
                                error = function(e) 0)
  minimum_rcond <- sqrt(sqrt(.Machine$double.eps))
  random_effect_ratio <- min(eigen_G) / max(eigen_G)
  c(value, list(
    par = fit$par, loglik = -value$nll, convergence = fit$convergence,
    message = fit$message, standardized_score = standardized_score,
    maximum_coordinate_score = score_diagnostics$maximum_coordinate,
    information_ratio = information_ratio,
    information_rcond = information_rcond, minimum_rcond = minimum_rcond,
    random_effect_ratio = random_effect_ratio, at_boundary = at_boundary,
    optimizer_refinement = "none",
    optimizer_refinement_iterations = 0L,
    qualified = fit$convergence == 0L && !at_boundary &&
      is.finite(value$nll) && standardized_score < score_tol &&
      is.finite(information_rcond) && information_rcond >= minimum_rcond &&
      random_effect_ratio > 1e-8
  ))
}

.sbjm_constancy_subjects <- function(data, analysis, random) {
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
      Z = if (random == "RI") matrix(1, length(ix), 1L) else cbind(1, time),
      time = time
    )
  })
  list(subjects = subjects, subject = subject, ids = ids)
}

.sbjm_constancy_order <- function(subject, baseline, analysis) {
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
      sbjm_fit_survival(subject, baseline),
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

  # One right-continuous post-jump process value and the full Stieltjes mass
  # are used at each distinct event time. Tied events are never ordered within
  # their common jump.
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

.sbjm_constancy_score_block <- function(cumulative, weight, information) {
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

.sbjm_constancy_statistic <- function(fit, order) {
  grid <- order
  cumulative <- t(grid$q) %*% fit$scores
  k <- length(fit$beta)
  mean_index <- seq_len(k)
  covariance_index <- k + seq_along(fit$par)
  overall <- .sbjm_constancy_score_block(
    cumulative, grid$increment, fit$information
  )
  mean <- .sbjm_constancy_score_block(
    cumulative[, mean_index, drop = FALSE], grid$increment,
    fit$information[mean_index, mean_index, drop = FALSE]
  )
  covariance <- .sbjm_constancy_score_block(
    cumulative[, covariance_index, drop = FALSE], grid$increment,
    fit$information[covariance_index, covariance_index, drop = FALSE]
  )
  path <- overall$path
  list(
    statistic = overall$statistic,
    mean = mean$statistic, covariance = covariance$statistic,
    grid = grid,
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

.sbjm_constancy_rng_streams <- function(seed, n) {
  old_kind <- RNGkind()
  old_seed_exists <- exists(".Random.seed", envir = .GlobalEnv,
                            inherits = FALSE)
  if (old_seed_exists) old_seed <- get(".Random.seed", envir = .GlobalEnv)
  on.exit({
    do.call(RNGkind, as.list(old_kind))
    if (old_seed_exists) {
      assign(".Random.seed", old_seed, envir = .GlobalEnv)
    } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      rm(".Random.seed", envir = .GlobalEnv)
    }
  }, add = TRUE)
  RNGkind("L'Ecuyer-CMRG")
  set.seed(seed)
  state <- get(".Random.seed", envir = .GlobalEnv)
  answer <- vector("list", n)
  for (i in seq_len(n)) {
    answer[[i]] <- state
    state <- parallel::nextRNGStream(state)
  }
  answer
}

.sbjm_constancy_stream_eval <- function(state, expression) {
  old_kind <- RNGkind()
  old_seed_exists <- exists(".Random.seed", envir = .GlobalEnv,
                            inherits = FALSE)
  if (old_seed_exists) old_seed <- get(".Random.seed", envir = .GlobalEnv)
  on.exit({
    do.call(RNGkind, as.list(old_kind))
    if (old_seed_exists) {
      assign(".Random.seed", old_seed, envir = .GlobalEnv)
    } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      rm(".Random.seed", envir = .GlobalEnv)
    }
  }, add = TRUE)
  RNGkind("L'Ecuyer-CMRG")
  assign(".Random.seed", state, envir = .GlobalEnv)
  force(expression)
}

.sbjm_constancy_simulate_null <- function(
    subjects, fit, random, state, restandardize) {
  answer <- .sbjm_constancy_stream_eval(state, {
    random_root <- t(chol(fit$covariance$G))
    residual_sd <- sqrt(fit$covariance$residual)
    lapply(subjects, function(subject) {
      random_effect <- drop(random_root %*% stats::rnorm(ncol(subject$Z)))
      simulated <- subject
      simulated$y <- drop(subject$X %*% fit$beta) +
        drop(subject$Z %*% random_effect) +
        stats::rnorm(length(subject$y), sd = residual_sd)
      simulated
    })
  })
  if (restandardize) {
    values <- unlist(lapply(answer, `[[`, "y"), use.names = FALSE)
    center <- mean(values)
    scale <- stats::sd(values)
    answer <- lapply(answer, function(subject) {
      subject$y <- (subject$y - center) / scale
      subject
    })
  }
  answer
}

.sbjm_constancy_bootstrap_draw <- function(attempt, context) {
  retried <- FALSE
  tryCatch({
    simulated <- .sbjm_constancy_simulate_null(
      context$subjects, context$observed_fit, context$random,
      context$streams[[attempt]], context$restandardize
    )
    refit <- .sbjm_constancy_lme4_refit(
      simulated, context$random, context$lme4, context$score_tol)
    retried <- isTRUE(refit$retried)
    if (is.null(refit$fit)) {
      error <- simpleError(refit$error)
      attr(error, "package_diagnostics") <- refit$package_diagnostics
      stop(error)
    }
    value <- .sbjm_constancy_statistic(refit$fit, context$observed_order)
    list(value = value[c("statistic", "mean", "covariance")],
         retried = refit$retried, score_root = refit$fit$standardized_score,
         information_rcond = refit$fit$information_rcond,
         package_diagnostics = refit$package_diagnostics)
  }, error = function(e) {
    attr(e, "retried") <- retried
    e
  })
}

.sbjm_constancy_bootstrap_worker <- function(attempt) {
  .sbjm_constancy_bootstrap_draw(
    attempt, get(".sbjm_constancy_bootstrap_context", envir = .GlobalEnv)
  )
}

.sbjm_constancy_parametric_bootstrap <- function(
    subjects, observed_fit, observed_order, observed_statistic, B, seed,
    random, restandardize,
    max_attempts = B + 20L, workers = 1L, progress = FALSE,
    score_tol = 1e-4, lme4_control = NULL) {
  streams <- .sbjm_constancy_rng_streams(seed, max_attempts)
  attempts <- data.frame(
    attempt = seq_len(max_attempts),
    accepted_rank = rep(NA_integer_, max_attempts),
    valid = rep(FALSE, max_attempts),
    retried = rep(FALSE, max_attempts),
    statistic = rep(NA_real_, max_attempts),
    mean = rep(NA_real_, max_attempts),
    covariance = rep(NA_real_, max_attempts),
    score_root = rep(NA_real_, max_attempts),
    information_rcond = rep(NA_real_, max_attempts),
    error = rep("", max_attempts),
    stringsAsFactors = FALSE
  )
  context <- list(subjects = subjects, observed_fit = observed_fit,
    observed_order = observed_order, streams = streams, random = random,
    restandardize = restandardize, score_tol = score_tol,
    lme4_control = lme4_control)
  cluster <- NULL
  worker_info <- NULL
  package_diagnostics <- rep("", max_attempts)
  if (workers > 1L) {
    cluster <- parallel::makeCluster(
      workers, type = if (.Platform$OS.type == "windows") "PSOCK" else "FORK"
    )
    on.exit(parallel::stopCluster(cluster), add = TRUE)
    # Set paths before deserializing any package-scoped worker inputs.
    initialize_paths <- function(paths) .libPaths(paths)
    environment(initialize_paths) <- baseenv()
    package_path <- getNamespaceInfo(asNamespace("splineBJM"), "path")
    parallel::clusterCall(cluster, initialize_paths,
      unique(c(dirname(package_path), .libPaths())))
    initialize_context <- function(context) {
      initialize <- get(".sbjm_constancy_lme4_context", asNamespace("splineBJM"))
      context$lme4 <- initialize(context$subjects, context$random, context$lme4_control)
      assign(".sbjm_constancy_bootstrap_context", context, envir = .GlobalEnv)
      context$lme4$provenance
    }
    environment(initialize_context) <- baseenv()
    worker_info <- parallel::clusterCall(cluster, initialize_context, context)
  } else {
    context$lme4 <- .sbjm_constancy_lme4_context(subjects, random, lme4_control)
    worker_info <- list(context$lme4$provenance)
  }
  accepted <- 0L
  attempts_used <- 0L
  repeat {
    failures <- attempts_used - accepted
    if (accepted >= B || failures > max_attempts - B) break
    # Limit the batch so no draw runs beyond the serial acceptance/failure cap.
    count <- min(workers, B - accepted, max_attempts - attempts_used,
                 max_attempts - B - failures + 1L)
    indices <- attempts_used + seq_len(count)
    values <- if (is.null(cluster)) {
      lapply(indices, .sbjm_constancy_bootstrap_draw, context = context)
    } else {
      parallel::parLapply(cluster, indices, .sbjm_constancy_bootstrap_worker)
    }
    for (j in seq_along(indices)) {
      attempt <- indices[j]
      result <- values[[j]]
      diagnostics <- if (inherits(result, "error")) attr(result, "package_diagnostics") else
        result$package_diagnostics
      package_diagnostics[attempt] <- if (is.null(diagnostics)) "" else diagnostics
      if (inherits(result, "error")) {
        attempts$retried[attempt] <- isTRUE(attr(result, "retried"))
        attempts$error[attempt] <- conditionMessage(result)
      } else {
        accepted <- accepted + 1L
        attempts$accepted_rank[attempt] <- accepted
        attempts$valid[attempt] <- TRUE
        attempts$retried[attempt] <- result$retried
        attempts$statistic[attempt] <- result$value$statistic
        attempts$mean[attempt] <- result$value$mean
        attempts$covariance[attempt] <- result$value$covariance
        attempts$score_root[attempt] <- result$score_root
        attempts$information_rcond[attempt] <- result$information_rcond
      }
    }
    attempts_used <- tail(indices, 1L)
    if (isTRUE(progress)) {
      message(sprintf("Bootstrap: %d/%d qualified; %d attempts; %d failed",
                      accepted, B, attempts_used, attempts_used - accepted))
    }
  }
  attempts <- attempts[seq_len(attempts_used), , drop = FALSE]
  attempts$rng_state <- I(streams[seq_len(attempts_used)])
  draws <- attempts[attempts$valid, , drop = FALSE]
  draws$replicate <- draws$accepted_rank
  draws <- draws[, c(
    "replicate", "attempt", "retried", "statistic", "mean", "covariance"
  ), drop = FALSE]
  observed <- c(
    overall = observed_statistic$statistic,
    mean = observed_statistic$mean,
    covariance = observed_statistic$covariance
  )
  all_valid <- nrow(draws) == B
  summarize <- function(component) {
    column <- if (component == "overall") "statistic" else component
    exceedances <- if (all_valid) {
      sum(draws[[column]] >= observed[[component]] - 1e-12)
    } else NA_integer_
    interval <- if (all_valid) {
      stats::binom.test(exceedances, B)$conf.int
    } else c(NA_real_, NA_real_)
    data.frame(
      component = component,
      observed = observed[[component]],
      valid_draws = nrow(draws),
      attempted_draws = attempts_used,
      failed_draws = attempts_used - nrow(draws),
      retried_draws = sum(draws$retried),
      exceedances = exceedances,
      p_value = if (all_valid) (1 + exceedances) / (B + 1) else NA_real_,
      p_mc_lower = interval[1L], p_mc_upper = interval[2L],
      row.names = NULL
    )
  }
  answer <- list(
    summary = do.call(rbind, lapply(names(observed), summarize)),
    draws = draws, attempts = attempts, all_valid = all_valid,
    max_attempts = max_attempts
  )
  answer$fit_diagnostics <- data.frame(attempt = seq_len(attempts_used),
      package_diagnostics = package_diagnostics[seq_len(attempts_used)])
  answer$worker_provenance <- worker_info
  answer
}

#' Test constancy of one longitudinal marker over event time
#'
#' Fits a constant Gaussian linear mixed model and tests whether its mean or
#' covariance parameters vary with latent event time. Censored event times enter
#' through a conditional expected score process, and the null law is calibrated
#' by a conditional full-refit parametric bootstrap.
#'
#' @details The null hypothesis is that the fixed mean coefficients, random-
#'   effect covariance, and residual variance are constant in latent event time
#'   within the selected RI or RIS Gaussian mixed-model family. The alternative
#'   is that at least one of these components varies with event time.
#'
#'   Let `s_i` be the stacked marginal Gaussian likelihood score evaluated at
#'   the null maximum-likelihood estimate, `A_i` its expected information, and
#'   `A = sum_i A_i`. Let `q_i(u)` be the conditional probability that the
#'   latent event time is at most `u`. For an observed event, `q_i(u)` is the
#'   usual indicator. For a censored event time it is computed from a Cox
#'   working model conditional on survival beyond the censoring time. With `W`
#'   satisfying `t(W) W = solve(A)`, the process is
#'   `B_n(u) = W sum_i q_i(u) s_i`. Because `A` is total rather than average
#'   information, no additional `n^(-1/2)` factor is used.
#'
#'   `Q_n` is the Stieltjes integral of the squared process norm with respect to
#'   `Fhat(u) = mean_i q_i(u)`. The full-grid implementation uses exactly one
#'   right-continuous post-jump process value and the complete aggregated mass
#'   at each distinct event time; it never orders subjects within a tie. The
#'   unresolved tail mass is retained at infinity with `q_i(infinity) = 1` and
#'   is not used to renormalize the finite masses. The default fit qualification
#'   requires `sqrt(S' solve(A) S) < 1e-4`, where
#'   `S = sum_i s_i`. Raw fitted scores are then used, matching fitted-score
#'   fluctuation tests. Consequently the terminal contribution is bounded by
#'   `1e-8` times the tail mass and is exactly zero only at an exact score root.
#'   This bound applies to both observed and bootstrap fits at the default
#'   score tolerance. With score tolerance `c`, the terminal contribution is bounded
#'   by `c^2` times the tail mass. Finite-grid errors also contain cross-terms;
#'   this terminal bound does not bound the difference from a refined statistic.
#'
#'   Both the observed null and every bootstrap null are Gaussian ML fits from
#'   `lme4` (`REML = FALSE`), with no custom covariance optimization or
#'   refinement. The default controls use `bobyqa` with `rhoend = 1e-10` and
#'   `maxfun = 100000`. Each worker builds its own reusable `lme4` template;
#'   the template is not updated using previous bootstrap draws. A nonqualified
#'   bootstrap refit is retried on the same data with fresh `lmer` setup and
#'   the same controls. Analytic score and expected-information evaluation
#'   uses the lme4 fixed-effect and covariance estimates directly.
#'   The score tolerance applies to both the observed and bootstrap fits.
#'   Numerical equivalence to earlier internally optimized results is
#'   dataset-specific; changing the observed fit also changes the generating
#'   null. Monte Carlo intervals do not cover numerical approximation or
#'   qualification-selection error.
#'
#'   Each bootstrap draw simulates new subject random effects and residuals from
#'   the fitted constant Gaussian mixed model, conditional on the realized
#'   baseline covariates, visit/design matrices, and survival/censoring record.
#'   The constant longitudinal null is refitted in every draw. The fitted Cox
#'   model and the complete `q_i(u)` grid are held fixed, as required for this
#'   conditional target. The reported value
#'   `(1 + sum(Q_n^* >= Q_n)) / (B + 1)` is an approximate plug-in conditional
#'   full-refit parametric-bootstrap p-value, not an exact finite-sample test.
#'   A Clopper--Pearson interval based on the unadjusted exceedance count and `B`
#'   describes Monte Carlo uncertainty only.
#'
#'   A failed refit is retried on the same simulated data. The first `B`
#'   qualified refits are retained within `max_attempts`; no p-value is returned
#'   if fewer than `B` qualify. Non-negligible discarded-draw rates make the
#'   sampled reference distribution conditional on numerical qualification and
#'   require separate sensitivity assessment. Package warnings/messages are saved
#'   by attempt in `bootstrap_fit_diagnostics`, including failed/retried fits.
#'   `bootstrap_worker_provenance` records loaded package paths, lme4 version
#'   and template-initialization diagnostics.
#'
#'   The conditional-expectation construction is project-specific. Its
#'   interpretation requires the constant conditional Gaussian longitudinal
#'   model after conditioning on the survival/design record, suitable
#'   independent censoring, non-informative observation times (or all ordering
#'   information represented in the Cox model), and correct Cox specification
#'   for interpreting `q_i(u)` as posterior event-time probabilities. Louis's
#'   observed-score identity supports `q_i(u) s_i` for a specified local
#'   threshold alternative, but does not by itself establish the null law or
#'   bootstrap consistency of the integrated statistic.
#'
#' @param data A raw data frame or an `sbjm_data` object from [sbjm_prepare()].
#' @param target One biomarker name. Required for raw data or a prepared object
#'   with multiple markers; optional for a one-marker prepared object. In wide
#'   data this names the biomarker column; in long data it names a marker value.
#' @param id,time,event_time,event Raw-data column names for subject ID,
#'   measurement time, observed event/censoring time, and event indicator
#'   (`1` = event, `0` = censored). Convert a censoring indicator before use.
#' @param format Raw-data layout, `"wide"` (default) or `"long"`.
#' @param marker,value Raw long-format marker-name and measurement-value columns.
#' @param baseline,transform,standardize Raw-data preparation settings passed to
#'   [sbjm_prepare()]. Transformations must be named by target. Continuous
#'   baseline covariates must already have training-subject mean zero and sample
#'   standard deviation one. Prepared inputs retain their existing settings;
#'   only `target`, not raw-data preparation arguments, may be supplied with them.
#' @param B Number of accepted parametric bootstrap draws.
#' @param seed Bootstrap seed.
#' @param random Constant-null random-effect structure, `"RIS"` or `"RI"`.
#' @param restandardize Whether to restandardize the simulated marker values in
#'   every draw, matching the preprocessing scale used by [sbjm_prepare()].
#' @param max_attempts Maximum bootstrap attempts, including failed refits.
#' @param workers Number of parallel bootstrap workers within this marker.
#'   Attempt-specific random streams preserve results across worker counts.
#' @param analysis `"full"` uses all subjects for CE-CvM; `"event"` fits and
#'   tests only observed-event subjects for CCA-CvM. For population-specific
#'   preprocessing, subset raw records before preparation or the raw-data call.
#' @param progress Whether to print accepted-draw and failure counts per batch.
#' @param ... Reserved to reject removed arguments and obsolete positional calls.
#'   Arguments after `random` must be named.
#' @param score_tol Positive threshold for the standardized joint score
#'   residual in observed and bootstrap fits. Defaults to `1e-4`.
#' @param lme4_control Optional `lme4::lmerControl()` object used for observed
#'   and bootstrap ML fits. `NULL` selects tight `bobyqa` controls.
#'
#' @references
#' Zeileis A, Hornik K (2007). Generalized M-fluctuation tests for parameter
#' instability. *Statistica Neerlandica*, 61, 488-508.
#' \doi{10.1111/j.1467-9574.2007.00371.x}
#'
#' Wang T, Merkle EC (2018). merDeriv: Derivative computations for linear mixed
#' effects models with application to robust standard errors. *Journal of
#' Statistical Software*, 87(C1). \doi{10.18637/jss.v087.c01}
#'
#' Wang T, Merkle EC, Anguera JA, Turner BM (2021). Score-based tests for
#' detecting heterogeneity in linear mixed models. *Behavior Research Methods*,
#' 53, 216-231. \doi{10.3758/s13428-020-01375-7}
#'
#' Louis TA (1982). Finding the observed information matrix when using the EM
#' algorithm. *Journal of the Royal Statistical Society, Series B*, 44,
#' 226-233. \doi{10.1111/j.2517-6161.1982.tb01203.x}
#'
#' Dufour J-M (2006). Monte Carlo tests with nuisance parameters: A general
#' approach to finite-sample inference and nonstandard asymptotics. *Journal of
#' Econometrics*, 133, 443-477. \doi{10.1016/j.jeconom.2005.06.007}
#'
#' Genest C, Remillard B (2008). Validity of the parametric bootstrap for
#' goodness-of-fit testing in semiparametric models. *Annales de l'Institut
#' Henri Poincare*, 44, 1096-1127. \doi{10.1214/07-AIHP148}
#'
#' @return An `sbjm_marker_test` containing the overall, mean, and covariance
#'   Cramer--von Mises statistics; full-refit parametric-bootstrap p-values and
#'   Monte Carlo intervals; the observed score process; bootstrap draws and
#'   attempts; and `sqrt(Q_n / n)` and `Q_n / n` descriptive magnitudes. These
#'   magnitudes are not standardized clinical effect sizes. Even within a
#'   dataset, comparisons across markers depend on marker-specific designs,
#'   noise, information, and eligibility sets.
#' @export
sbjm_test_marker <- function(
    data, B = 199L, seed = 1L, random = c("RIS", "RI"), ...,
    restandardize = TRUE, max_attempts = B + 20L,
    workers = 1L, analysis = c("full", "event"), progress = FALSE,
    score_tol = 1e-4, lme4_control = NULL,
    target = NULL, id = "subject_id", time = "time",
    event_time = "fup_time", event = "evt", format = c("wide", "long"),
    marker = "oc", value = "y", baseline = NULL, transform = NULL,
    standardize = TRUE) {
  if (length(list(...))) {
    stop(paste("Use named screening arguments after random; maxit, trim,",
      "bootstrap_engine and bootstrap_refine were removed. Use",
      "lme4_control and score_tol for observed and bootstrap fits."), call. = FALSE)
  }
  if (is.null(target) && inherits(data, "sbjm_data") &&
      length(data$markers) == 1L) target <- data$markers
  if (!is.character(target) || length(target) != 1L ||
      is.na(target) || !nzchar(target)) {
    stop("target must name one biomarker; it is required for raw or multi-marker data.",
         call. = FALSE)
  }
  if (inherits(data, "sbjm_data")) {
    if (!missing(id) || !missing(time) || !missing(event_time) ||
        !missing(event) || !missing(format) || !missing(marker) ||
        !missing(value) || !missing(baseline) || !missing(transform) ||
        !missing(standardize)) {
      stop("prepared data already contain column mappings and preprocessing; supply only target.",
           call. = FALSE)
    }
    if (!target %in% data$markers) {
      stop("target is not present in the prepared data.", call. = FALSE)
    }
    if (length(data$markers) > 1L) {
      long <- as.data.frame(data$data)
      selected <- long[as.character(long$oc) == target, , drop = FALSE]
      if (length(setdiff(long$subject_id, selected$subject_id))) {
        stop("subjects have no usable target observations; prepare the intended target cohort first.",
             call. = FALSE)
      }
      selected$oc <- factor(selected$oc, levels = target)
      data$data <- data.table::as.data.table(selected)
      data$markers <- target
    }
  } else {
    data <- sbjm_prepare(data, id = id, time = time, event_time = event_time,
      event = event, markers = target, baseline = baseline,
      format = match.arg(format), marker = marker, value = value,
      transform = transform, standardize = standardize)
  }
  if (!isTRUE(data$outcome_observed)) {
    stop("event and censoring outcomes are required.", call. = FALSE)
  }
  random <- match.arg(toupper(random), c("RIS", "RI"))
  analysis <- match.arg(analysis)
  if (!is.numeric(score_tol) || length(score_tol) != 1L ||
      !is.finite(score_tol) || score_tol <= 0) {
    stop("score_tol must be a positive finite number.", call. = FALSE)
  }
  if (is.null(lme4_control)) lme4_control <- .sbjm_constancy_lme4_control()
  if (length(workers) != 1L || !is.numeric(workers) || !is.finite(workers) ||
      workers < 1 || workers != as.integer(workers)) {
    stop("workers must be a positive integer.", call. = FALSE)
  }
  workers <- as.integer(workers)
  B <- as.integer(B)
  seed <- as.integer(seed)
  max_attempts <- as.integer(max_attempts)

  if (length(B) != 1L || is.na(B) || B < 1L ||
      length(max_attempts) != 1L || is.na(max_attempts) || max_attempts < B) {
    stop("B must be positive and max_attempts must be at least B.", call. = FALSE)
  }
  prepared <- .sbjm_constancy_subjects(data, analysis, random)
  names(prepared$subjects) <- prepared$ids
  fit_started <- proc.time()[["elapsed"]]
  fit <- .sbjm_constancy_fit(prepared$subjects, random, lme4_control, score_tol)
  fit_seconds <- proc.time()[["elapsed"]] - fit_started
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
  order <- .sbjm_constancy_order(prepared$subject, data$baseline, analysis)
  observed <- .sbjm_constancy_statistic(fit, order)

  bootstrap_started <- proc.time()[["elapsed"]]
  bootstrap <- .sbjm_constancy_parametric_bootstrap(
    prepared$subjects, fit, order, observed, B, seed, random,
    restandardize, max_attempts, workers, progress, score_tol, lme4_control
  )
  bootstrap_seconds <- proc.time()[["elapsed"]] - bootstrap_started
  overall <- bootstrap$summary[bootstrap$summary$component == "overall", ]
  n <- length(prepared$subjects)
  observed_statistic <- c(
    overall = observed$statistic,
    mean = observed$mean,
    covariance = observed$covariance
  )
  effect <- data.frame(
    component = names(observed_statistic),
    statistic = unname(observed_statistic),
    integrated_score_drift = sqrt(unname(observed_statistic) / n),
    integrated_score_drift_squared = unname(observed_statistic) / n,
    bootstrap_p_value = bootstrap$summary$p_value[
      match(names(observed_statistic), bootstrap$summary$component)
    ],
    row.names = NULL
  )
  visits <- vapply(prepared$subjects, function(x) length(x$y), integer(1L))
  structure(list(
    marker = data$markers,
    test = data.frame(
      analysis = if (analysis == "full") "conditional expected score process" else
        "complete-case score process",
      random = random, subjects = n,
      events = sum(prepared$subject$evt),
      censored = sum(prepared$subject$evt == 0L), observations = sum(visits),
      median_visits = stats::median(visits),
      q1_visits = unname(stats::quantile(visits, .25)),
      q3_visits = unname(stats::quantile(visits, .75)),
      one_visit_fraction = mean(visits == 1L),
      measurement_time_min = min(unlist(lapply(
        prepared$subjects, `[[`, "time"
      ))),
      measurement_time_max = max(unlist(lapply(
        prepared$subjects, `[[`, "time"
      ))),
      statistic = observed$statistic,
      mean_statistic = observed$mean,
      covariance_statistic = observed$covariance,
      grid = "full",
      grid_points_retained = nrow(observed$process),
      bootstrap_B = B,
      bootstrap_attempts = nrow(bootstrap$attempts),
      bootstrap_failures = sum(!bootstrap$attempts$valid),
      bootstrap_retries = sum(bootstrap$draws$retried),
      bootstrap_failed_retries = sum(bootstrap$attempts$retried[!bootstrap$attempts$valid]),
      p_value = overall$p_value,
      p_mc_lower = overall$p_mc_lower,
      p_mc_upper = overall$p_mc_upper,
      evaluable = bootstrap$all_valid,
      score_root_residual = fit$standardized_score,
      score_root_gate = score_tol,
      terminal_atom_contribution = if (any(observed$process$terminal)) {
        sum(observed$process$integration_weight[observed$process$terminal] *
              observed$process$score[observed$process$terminal])
      } else 0,
      primary_calibration = "conditional full-refit parametric bootstrap",
      p_value_target = "plug-in conditional fitted-null tail probability",
      observed_fit_seconds = fit_seconds,
      bootstrap_seconds = bootstrap_seconds,
      total_seconds = fit_seconds + bootstrap_seconds
    ),
    effect = effect,
    process = observed$process,
    bootstrap = bootstrap$summary,
    bootstrap_draws = bootstrap$draws,
    bootstrap_attempts = bootstrap$attempts,
    bootstrap_fit_diagnostics = bootstrap$fit_diagnostics,
    bootstrap_worker_provenance = bootstrap$worker_provenance,
    null = fit,
    event_time = order[c("tail_probability", "warnings")],
    settings = list(
      analysis = analysis, random = random, B = B, seed = seed, workers = workers,
      engine = "lme4", refinement = FALSE, score_tol = score_tol,
      lme4_control = lme4_control,
      restandardize = restandardize, max_attempts = max_attempts,
      calibration = paste(
        "Gaussian longitudinal outcomes simulated under the fitted constant",
        "null; longitudinal null refitted in every accepted draw"
      ),
      conditional_on_realized_visit_survival_design = TRUE,
      event_order_probabilities_refitted = FALSE,
      longitudinal_null_refitted = TRUE,
      raw_fitted_scores = TRUE,
      score_root_correction = FALSE,
      qualification_conditioning_possible = any(!bootstrap$attempts$valid),
      moment_equations = paste(
        "joint Gaussian linear-mixed-model likelihood scores with one",
        "expected-information standardization"
      ),
      lts = FALSE, event_time_spline = FALSE
    )
  ), class = "sbjm_marker_test")
}

#' @export
print.sbjm_marker_test <- function(x, ...) {
  overall <- x$effect[x$effect$component == "overall", ]
  cat("<sbjm_marker_test>", x$marker, "\n")
  cat(" ", if (x$settings$analysis == "event") "CCA" else "CE",
      x$test$random, "CvM:",
      signif(x$test$statistic, 6), "\n")
  cat("  parametric-bootstrap p:", signif(x$test$p_value, 4),
      "(", nrow(x$bootstrap_draws), "/", x$test$bootstrap_B, "accepted draws)\n")
  if (!isTRUE(x$test$evaluable)) cat("  Unevaluable: insufficient qualified bootstrap draws.\n")
  cat("  sqrt(Q_n / n):", signif(overall$integrated_score_drift, 6), "\n")
  invisible(x)
}
