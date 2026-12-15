# Standalone R61-derived one-biomarker data-generating family.
#
# This keeps the executable R61 Weibull PH law, visit process, nonlinear mean
# curves, RIS covariance anchor, and residual anchor. The testing null is new:
# theta=0 fixes every event-time-indexed mean coefficient at raw u_ref=6 and
# fixes both variance components. theta=1 reproduces the full R61
# dual-increasing truth. R61's historical C0 OFAT cell is not this null because
# C0 retained an event-time-varying mean.

bjm_screen_r61_protocol <- list(
  id = "standalone_r61_univariate_constancy_family_v1",
  upstream_revision = "R61",
  upstream_source_manifest_sha256 =
    "b31d2f8b64a7ee43d5bfdc33c621bf10fd6f6246c13dae124fad41e4905d382f",
  upstream_dgp_file_sha256 =
    "97d704bc4ce7bacbfe81a124276bada5e8df73b311e67b0d5e084a5f679a9542",
  event_time_variable = "tilde_T",
  event_time_units = "original raw event-time units",
  u_ref = 6,
  visit_gap = 0.30,
  Omega0 = matrix(c(25, 5, 5, 64), 2L, 2L),
  sigma2_0 = 50,
  survival = list(lambda = 0.01, shape = 2.5, beta = c(-0.1, 0.1)),
  baseline_support = list(V1 = c(0, 5), V2 = c(0, 10)),
  standard_censoring = list(
    family = "scaled_beta_a1", lower = 2, upper = 13, beta_shape = 1,
    target = 0.28
  ),
  heavy_censoring = list(
    family = "scaled_beta_a1", lower = 2, upper = 13,
    beta_shape = 0.474409169164, target = 0.50,
    calibration_seed = 2026081301L, calibration_n = 500000L,
    calibration_status = "provisional CTQ calibration; verify with sealed LSF pilot"
  ),
  master_seed = 8192026L
)

bjm_screen_r61_beta0 <- function(u) {
  (u - 20) * (u + 20) * (u - 50) / 200 + 10
}

bjm_screen_r61_betat <- function(u) {
  (u + 20) * (u - 20)^2 / 200
}

bjm_screen_r61_g <- function(u) {
  (u - 35) * (u - 32) * (u - 1) / 500 + 3
}

bjm_screen_r61_mean_coefficients <- function(u, theta,
                                              u_ref = bjm_screen_r61_protocol$u_ref) {
  if (length(theta) != 1L || !is.finite(theta) || theta < 0 || theta > 1) {
    stop("theta must be one value in [0, 1].", call. = FALSE)
  }
  interpolate <- function(curve) curve(u_ref) + theta * (curve(u) - curve(u_ref))
  cbind(
    intercept = interpolate(bjm_screen_r61_beta0),
    measurement_time = interpolate(bjm_screen_r61_betat),
    V1 = interpolate(bjm_screen_r61_g),
    V2 = 2 * interpolate(bjm_screen_r61_g)
  )
}

bjm_screen_r61_effect_index <- function(
    alternative = c("null", "mean", "random_effect_variance",
                    "residual_variance", "combined"), theta = 0) {
  alternative <- match.arg(alternative)
  if (length(theta) != 1L || !is.finite(theta) || theta < 0 || theta > 1) {
    stop("theta must be one value in [0, 1].", call. = FALSE)
  }
  if (alternative == "null" && theta != 0) {
    stop("the null scenario requires theta=0.", call. = FALSE)
  }
  c(
    mean = if (alternative %in% c("mean", "combined")) theta else 0,
    omega = if (alternative %in% c("random_effect_variance", "combined"))
      theta else 0,
    residual = if (alternative %in% c("residual_variance", "combined"))
      theta else 0
  )
}

.bjm_screen_hash_seed <- function(...) {
  key <- paste(..., collapse = "|")
  hash <- 104729
  for (byte in utf8ToInt(enc2utf8(key))) {
    hash <- (131 * hash + byte + 1) %% 2147483646
  }
  as.integer(hash + 1)
}

.bjm_screen_rng_streams <- function(seed, names) {
  old_kind <- RNGkind()
  on.exit(do.call(RNGkind, as.list(old_kind)), add = TRUE)
  old_seed_exists <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (old_seed_exists) old_seed <- get(".Random.seed", envir = .GlobalEnv)
  on.exit({
    if (old_seed_exists) {
      assign(".Random.seed", old_seed, envir = .GlobalEnv)
    } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      rm(".Random.seed", envir = .GlobalEnv)
    }
  }, add = TRUE)
  RNGkind("L'Ecuyer-CMRG")
  set.seed(as.integer(seed))
  state <- get(".Random.seed", envir = .GlobalEnv)
  out <- vector("list", length(names))
  names(out) <- names
  for (i in seq_along(names)) {
    out[[i]] <- state
    state <- parallel::nextRNGStream(state)
  }
  out
}

.bjm_screen_stream_eval <- function(state, expression) {
  old_seed_exists <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (old_seed_exists) old_seed <- get(".Random.seed", envir = .GlobalEnv)
  on.exit({
    if (old_seed_exists) {
      assign(".Random.seed", old_seed, envir = .GlobalEnv)
    } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      rm(".Random.seed", envir = .GlobalEnv)
    }
  }, add = TRUE)
  assign(".Random.seed", state, envir = .GlobalEnv)
  force(expression)
}

bjm_screen_r61_event_process <- function(
    n, replication = 1L, censoring = c("standard", "heavy"),
    master_seed = bjm_screen_r61_protocol$master_seed) {
  n <- as.integer(n); replication <- as.integer(replication)
  censoring <- match.arg(censoring)
  if (length(n) != 1L || is.na(n) || n < 1L ||
      length(replication) != 1L || is.na(replication) || replication < 1L) {
    stop("n and replication must be positive integers.", call. = FALSE)
  }
  censor <- bjm_screen_r61_protocol[[paste0(censoring, "_censoring")]]
  cohort_seed <- .bjm_screen_hash_seed(
    bjm_screen_r61_protocol$id, master_seed, n, replication, "cohort"
  )
  stream_names <- c("V", "event", "censor", "random_effect", "residual")
  streams <- .bjm_screen_rng_streams(cohort_seed, stream_names)
  V <- .bjm_screen_stream_eval(streams$V, cbind(
    V1 = stats::runif(n, 0, 5), V2 = stats::runif(n, 0, 10)
  ))
  event_uniform <- .bjm_screen_stream_eval(streams$event, stats::runif(n))
  lp <- -0.1 * V[, "V1"] + 0.1 * V[, "V2"]
  tilde_T <- (-log(event_uniform) / (0.01 * exp(lp)))^(1 / 2.5)
  censor_uniform <- .bjm_screen_stream_eval(streams$censor, stats::runif(n))
  C <- censor$lower + (censor$upper - censor$lower) *
    censor_uniform^(1 / censor$beta_shape)
  T <- pmin(tilde_T, C)
  Delta <- as.integer(tilde_T <= C)
  list(
    n = n, replication = replication, censoring = censoring,
    censoring_contract = censor, cohort_seed = cohort_seed,
    stream_names = stream_names, streams = streams, V = V,
    event_uniform = event_uniform, censor_uniform = censor_uniform,
    tilde_T = tilde_T, C = C, T = T, Delta = Delta,
    actual_censoring = mean(Delta == 0L)
  )
}

bjm_screen_r61_generate <- function(
    n = 200L, replication = 1L,
    alternative = c("null", "mean", "random_effect_variance",
                    "residual_variance", "combined"),
    theta = 0, censoring = c("standard", "heavy"),
    master_seed = bjm_screen_r61_protocol$master_seed) {
  if (!requireNamespace("data.table", quietly = TRUE)) {
    stop("Package 'data.table' is required by the R61 DGP.", call. = FALSE)
  }
  n <- as.integer(n); replication <- as.integer(replication)
  alternative <- match.arg(alternative); censoring <- match.arg(censoring)
  if (length(n) != 1L || is.na(n) || n < 20L ||
      length(replication) != 1L || is.na(replication) || replication < 1L) {
    stop("n must be at least 20 and replication must be positive.",
         call. = FALSE)
  }
  effect <- bjm_screen_r61_effect_index(alternative, theta)
  event_process <- bjm_screen_r61_event_process(
    n = n, replication = replication, censoring = censoring,
    master_seed = master_seed
  )
  censor <- event_process$censoring_contract
  cohort_seed <- event_process$cohort_seed
  stream_names <- event_process$stream_names
  streams <- event_process$streams
  V <- event_process$V
  tilde_T <- event_process$tilde_T
  C <- event_process$C
  T <- event_process$T
  Delta <- event_process$Delta

  latent_b <- .bjm_screen_stream_eval(
    streams$random_effect, matrix(stats::rnorm(2L * n), nrow = n, ncol = 2L)
  )
  omega_multiplier <- exp(effect[["omega"]] * log(2) * tilde_T / 12)
  omega_root <- t(chol(bjm_screen_r61_protocol$Omega0))
  random_effect <- t(vapply(seq_len(n), function(i) {
    sqrt(omega_multiplier[i]) * drop(omega_root %*% latent_b[i, ])
  }, numeric(2L)))

  max_visits <- floor(censor$upper / bjm_screen_r61_protocol$visit_gap) + 1L
  innovation <- .bjm_screen_stream_eval(
    streams$residual, matrix(stats::rnorm(n * max_visits), nrow = n)
  )
  residual_multiplier <- exp(effect[["residual"]] * log(2) * tilde_T / 12)
  residual_variance <- bjm_screen_r61_protocol$sigma2_0 * residual_multiplier

  ids <- sprintf("s%06d", seq_len(n))
  rows <- vector("list", n)
  for (i in seq_len(n)) {
    t <- seq(0, T[i], by = bjm_screen_r61_protocol$visit_gap)
    coefficients <- drop(bjm_screen_r61_mean_coefficients(
      tilde_T[i], effect[["mean"]]
    ))
    true_mean <- coefficients[["intercept"]] +
      coefficients[["measurement_time"]] * t +
      coefficients[["V1"]] * V[i, "V1"] +
      coefficients[["V2"]] * V[i, "V2"]
    rows[[i]] <- data.table::data.table(
      subject_id = ids[i], t = t,
      Y = true_mean + random_effect[i, 1L] + random_effect[i, 2L] * t +
        sqrt(residual_variance[i]) * innovation[i, seq_along(t)],
      T = T[i], Delta = Delta[i], tilde_T = tilde_T[i], C = C[i],
      V1 = V[i, "V1"], V2 = V[i, "V2"], true_mean = true_mean,
      random_intercept = random_effect[i, 1L],
      random_slope = random_effect[i, 2L],
      omega_multiplier = omega_multiplier[i],
      residual_variance = residual_variance[i]
    )
  }
  long <- data.table::rbindlist(rows)
  subject <- data.table::data.table(
    subject_id = ids, T = T, Delta = Delta, tilde_T = tilde_T, C = C,
    V1 = V[, "V1"], V2 = V[, "V2"],
    latent_b0 = latent_b[, 1L], latent_b1 = latent_b[, 2L],
    random_intercept = random_effect[, 1L],
    random_slope = random_effect[, 2L],
    omega_multiplier = omega_multiplier,
    residual_variance = residual_variance
  )
  prepared <- bjm_screen_prepare(
    as.data.frame(long), baseline = c("V1", "V2"),
    standardize_baseline = TRUE, standardize_value = TRUE
  )
  list(
    protocol = bjm_screen_r61_protocol,
    config = list(
      n = n, replication = replication, alternative = alternative,
      theta = theta, effect_index = effect, censoring = censoring,
      censoring_contract = censor, cohort_seed = cohort_seed,
      stream_names = stream_names, u_ref = bjm_screen_r61_protocol$u_ref
    ),
    subject = subject, long = long, prepared = prepared,
    actual_censoring = mean(Delta == 0L)
  )
}
