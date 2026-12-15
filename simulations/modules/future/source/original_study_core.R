# Section 4.2 uses the original, unbounded event time. The optional
# two-part control is outside this experiment. See scripts/core.R for fitting.
suppressPackageStartupMessages(library(splineBJM))
data.table::setDTthreads(1L)

fb_config <- list(tau = 8, landmark = 2, future = c(3, 4, 5, 6),
  history_times = seq(0, 2, .5), history = c(1.25, 1.325, 1.4, 1.475, 1.55),
  V = .5, G = diag(c(.36, .0144)), sigma2 = .36,
  df = 9L, n_int = 32L, smoothing = "hfs",
  lambda = c(intercept = 1, time = 1, baseline = 1),
  maxit = 1000L, tol = 1e-6, hfs_maxit = 100L, prediction_step = .025,
  oracle_nodes = 160L, y_grid = seq(-6, 18, length.out = 1201L))

fb_generate <- function(n, a, seed, arm = c("original", "tp_control"), cfg = fb_config) {
  arm <- match.arg(arm)
  set.seed(seed)
  V <- rnorm(n)
  U <- rexp(n, rate = exp(.3 * V) / 6)
  C <- runif(n, 5, 10)
  followup <- pmin(U, C)
  b <- matrix(rnorm(2L * n), n, 2L) %*% chol(cfg$G)
  u_mean <- if (arm == "original") U else pmin(U, cfg$tau)
  visits <- lapply(followup, function(x) seq(0, x, by = .5))
  id <- rep(seq_len(n), lengths(visits)); visit <- unlist(visits, use.names = FALSE)
  y <- 1 + .5 * V[id] + (.15 + .075 * a * (u_mean[id] - 4)) * visit +
    b[id, 1L] + b[id, 2L] * visit + rnorm(length(id), sd = sqrt(cfg$sigma2))
  raw <- data.frame(id = id, visit = visit, V = V[id], marker = y,
    followup = followup[id], event = as.integer(U[id] <= C[id]))
  list(raw = raw, subjects = data.frame(id = seq_len(n), V = V, U = U, C = C,
    followup = followup, event = as.integer(U <= C)), arm = arm, a = a, seed = seed)
}

fb_normal_mixture <- function(weight, mean, sd, grid) {
  stopifnot(all(is.finite(c(weight, mean, sd))), all(weight >= 0), all(sd > 0))
  weight <- weight / sum(weight)
  z <- outer(grid, mean, "-") / rep(sd, each = length(grid))
  mu <- sum(weight * mean)
  list(weight = weight, component_mean = mean, component_sd = sd,
    mean = mu, variance = sum(weight * (sd^2 + (mean - mu)^2)),
    density = drop((dnorm(z) / rep(sd, each = length(grid))) %*% weight),
    cdf = drop(pnorm(z) %*% weight))
}

fb_oracle <- function(a, t, arm = c("original", "tp_control"),
                      cfg = fb_config, nodes = cfg$oracle_nodes) {
  arm <- match.arg(arm)
  r <- cfg$history_times; Z <- cbind(1, r); z <- c(1, t)
  Sigma <- Z %*% cfg$G %*% t(Z) + diag(cfg$sigma2, length(r))
  inv <- solve(Sigma); K <- drop(z %*% cfg$G %*% t(Z) %*% inv)
  v <- drop(z %*% cfg$G %*% z + cfg$sigma2 - K %*% Z %*% cfg$G %*% z)
  rate <- exp(.3 * cfg$V) / 6
  q <- statmod::gauss.quad(nodes, kind = "legendre")
  if (arm == "original") {
    x <- (q$nodes + 1) / 2
    u <- t + x / (1 - x)
    logmass <- log(q$weights / 2) - 2 * log1p(-x) + log(rate) - rate * u
  } else {
    u <- c(t + (q$nodes + 1) * (cfg$tau - t) / 2, cfg$tau)
    logmass <- c(log(q$weights * (cfg$tau - t) / 2) + log(rate) - rate * head(u, -1),
                 -rate * cfg$tau)
  }
  slopes <- .15 + .075 * a * (u - 4)
  residual <- cfg$history - (1 + .5 * cfg$V + outer(r, slopes))
  ll <- -.5 * colSums(residual * (inv %*% residual))
  lw <- logmass + ll; w <- exp(lw - max(lw)); w <- w / sum(w)
  means <- 1 + .5 * cfg$V + t * slopes + drop(K %*% residual)
  ans <- fb_normal_mixture(w, means, rep(sqrt(v), length(u)), cfg$y_grid)
  ans$posterior_tail_mass <- sum(w[u > cfg$tau | (arm == "tp_control" & u == cfg$tau)])
  ans$conditional_variance <- v
  ans
}

fb_history_data <- function(cfg = fb_config) {
  # No event/censoring times or future measurements are provided to prediction.
  data.frame(id = 1, visit = cfg$history_times, V = cfg$V, marker = cfg$history)
}

fb_trapz <- function(y, x = fb_config$y_grid) sum(diff(x) * (head(y, -1) + tail(y, -1)) / 2)

fb_quantile <- function(mixture, probs = c(.1, .5, .9)) {
  vapply(probs, function(p) {
    bounds <- range(qnorm(p, mixture$component_mean, mixture$component_sd)) + c(-1, 1)
    uniroot(function(y) sum(mixture$weight * pnorm(y, mixture$component_mean,
      mixture$component_sd)) - p, bounds, tol = 1e-9)$root
  }, numeric(1))
}

fb_score <- function(pred, truth, t, cfg = fb_config) {
  q_error <- fb_quantile(pred) - fb_quantile(truth)
  data.frame(t = t, predicted_mean = pred$mean, true_mean = truth$mean,
    mean_error = pred$mean - truth$mean, squared_mean_error = (pred$mean - truth$mean)^2,
    predicted_variance = pred$variance, true_variance = truth$variance,
    variance_error = pred$variance - truth$variance,
    density_ise = fb_trapz((pred$density - truth$density)^2, cfg$y_grid),
    cdf_ise = fb_trapz((pred$cdf - truth$cdf)^2, cfg$y_grid),
    total_variation_grid = .5 * fb_trapz(abs(pred$density - truth$density), cfg$y_grid),
    cdf_sup_grid = max(abs(pred$cdf - truth$cdf)),
    wasserstein1_grid = fb_trapz(abs(pred$cdf - truth$cdf), cfg$y_grid),
    quantile10_error = q_error[1], quantile50_error = q_error[2], quantile90_error = q_error[3],
    truth_grid_mass = tail(truth$cdf, 1) - truth$cdf[1],
    predicted_grid_mass = tail(pred$cdf, 1) - pred$cdf[1])
}

fb_run_one <- function(n, a, replicate, arm, seed, cfg = fb_config, save_fit = FALSE) {
  started <- proc.time()[["elapsed"]]; warnings <- character()
  dat <- fb_generate(n, a, seed, arm, cfg)
  fit <- tryCatch(withCallingHandlers(fb_fit(dat, cfg), warning = function(w) {
    warnings <<- c(warnings, conditionMessage(w)); invokeRestart("muffleWarning")
  }), error = identity)
  ok <- !inherits(fit, "error"); qualified <- ok && isTRUE(fit$fit$qualified)
  diag <- data.frame(n = n, a = a, replicate = replicate, arm = arm, seed = seed,
    fit_returned = ok, qualified = qualified,
    em_converged = ok && isTRUE(fit$fit$converged),
    smoothing_converged = ok && isTRUE(fit$fit$lambda_converged),
    hfs_stop_reason = if(ok) fit$fit$hfs_stop_reason else NA_character_,
    iterations = if(ok) fit$fit$iterations else NA_integer_,
    basis_lower = if(ok) fit$fit$basis_boundary[1] else NA_real_,
    basis_upper_gap = if(ok) cfg$tau - fit$fit$basis_boundary[2] else NA_real_,
    solve_min_rcond = if(ok) fit$fit$solve_min_rcond else NA_real_,
    censoring_fraction = mean(dat$subjects$event == 0),
    known_tail_count = sum(dat$subjects$followup >= cfg$tau),
    fit_seconds = proc.time()[["elapsed"]] - started,
    error = if(ok) "" else conditionMessage(fit), warnings = paste(unique(warnings), collapse = " | "))
  metrics <- curves <- NULL
  # Keep numerical predictions for all returned fits, with explicit qualification flags.
  # Primary summaries must never silently turn nonconverged estimates into successful fits.
  if (ok) {
    prediction <- tryCatch(fb_predictions(fit, cfg), error = identity)
    if (inherits(prediction, "error")) {
      diag$error <- paste("Prediction:", conditionMessage(prediction))
    } else {
      truth <- lapply(cfg$future, function(t) fb_oracle(a, t, arm, cfg))
      metrics <- do.call(rbind, Map(function(p, o, t) fb_score(p, o, t, cfg), prediction, truth, cfg$future))
      for (nm in c("n", "a", "replicate", "arm", "seed", "qualified")) metrics[[nm]] <- diag[[nm]]
      curves <- lapply(seq_along(cfg$future), function(j) list(t = cfg$future[j],
        density = prediction[[j]]$density, cdf = prediction[[j]]$cdf))
    }
  }
  diag$prediction_returned <- !is.null(metrics)
  diag$total_seconds <- proc.time()[["elapsed"]] - started
  list(diagnostics = diag, metrics = metrics, curves = curves, config = cfg,
       fit = if (save_fit && ok) fit else NULL)
}
