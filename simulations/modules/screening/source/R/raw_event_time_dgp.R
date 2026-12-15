# Raw-event-time Shen--Li mean plus log-linear variance extension.
#
# This file is designed to be added to the immutable source snapshot from
# r61_constancy_validation_v3_20260820T171631Z.  It deliberately calls the
# sealed bjm_screen_r61_generate() implementation when all four raw
# coefficients are zero.  Consequently the null long data, subject data, and
# prepared analysis data are byte-for-byte identical to the sealed null DGP.

bjm_screen_raw_event_time_protocol <- list(
  id = "raw_event_time_shen_li_logvariance_v1",
  base_protocol_id = bjm_screen_r61_protocol$id,
  raw_event_time_variable = "tilde_T",
  raw_event_time_units = "original Weibull event-time units",
  transform = "identity: no centering, scaling, percentile mapping, or pivot",
  beta_0 = unname(bjm_screen_r61_mean_coefficients(
    bjm_screen_r61_protocol$u_ref, 0
  )[1L, "intercept"]),
  beta_t = unname(bjm_screen_r61_mean_coefficients(
    bjm_screen_r61_protocol$u_ref, 0
  )[1L, "measurement_time"]),
  beta_V = c(
    V1 = unname(bjm_screen_r61_mean_coefficients(
      bjm_screen_r61_protocol$u_ref, 0
    )[1L, "V1"]),
    V2 = unname(bjm_screen_r61_mean_coefficients(
      bjm_screen_r61_protocol$u_ref, 0
    )[1L, "V2"])
  ),
  G0 = bjm_screen_r61_protocol$Omega0,
  sigma_e0_squared = bjm_screen_r61_protocol$sigma2_0,
  visit_gap = bjm_screen_r61_protocol$visit_gap,
  coefficient_units = c(
    nu0 = "marker units per raw event-time unit",
    nu1 = paste(
      "marker units per measurement-time unit per raw event-time unit"
    ),
    gamma = "log random-effect variance multiplier per raw event-time unit",
    delta = "log residual-variance multiplier per raw event-time unit"
  )
)

.bjm_screen_raw_coefficients <- function(nu0, nu1, gamma, delta) {
  value <- c(nu0 = nu0, nu1 = nu1, gamma = gamma, delta = delta)
  if (length(value) != 4L || any(!is.finite(value))) {
    stop("nu0, nu1, gamma, and delta must be finite scalars.",
         call. = FALSE)
  }
  if (any(abs(value) > 2)) {
    stop("raw coefficients with absolute value above 2 are outside the audit envelope.",
         call. = FALSE)
  }
  value
}

bjm_screen_raw_event_time_generate <- function(
    n = 200L, replication = 1L, nu0 = 0, nu1 = 0, gamma = 0, delta = 0,
    censoring = c("standard", "heavy"),
    master_seed = bjm_screen_r61_protocol$master_seed) {
  if (!requireNamespace("data.table", quietly = TRUE)) {
    stop("Package 'data.table' is required by the raw-event-time DGP.",
         call. = FALSE)
  }
  n <- as.integer(n)
  replication <- as.integer(replication)
  censoring <- match.arg(censoring)
  coefficients <- .bjm_screen_raw_coefficients(nu0, nu1, gamma, delta)
  if (length(n) != 1L || is.na(n) || n < 20L ||
      length(replication) != 1L || is.na(replication) || replication < 1L) {
    stop("n must be at least 20 and replication must be positive.",
         call. = FALSE)
  }

  # Preserve the sealed null code path exactly.  Only metadata is appended.
  if (all(coefficients == 0)) {
    value <- bjm_screen_r61_generate(
      n = n, replication = replication, alternative = "null", theta = 0,
      censoring = censoring, master_seed = master_seed
    )
    value$config$raw_event_time_protocol_id <-
      bjm_screen_raw_event_time_protocol$id
    value$config$raw_coefficients <- coefficients
    value$config$raw_event_time_transform <- "identity"
    return(value)
  }

  event_process <- bjm_screen_r61_event_process(
    n = n, replication = replication, censoring = censoring,
    master_seed = master_seed
  )
  censor <- event_process$censoring_contract
  streams <- event_process$streams
  V <- event_process$V
  tilde_T <- event_process$tilde_T
  C <- event_process$C
  T <- event_process$T
  Delta <- event_process$Delta

  latent_b <- .bjm_screen_stream_eval(
    streams$random_effect,
    matrix(stats::rnorm(2L * n), nrow = n, ncol = 2L)
  )
  log_random_variance_multiplier <- coefficients[["gamma"]] * tilde_T
  log_residual_variance_multiplier <- coefficients[["delta"]] * tilde_T
  if (any(!is.finite(c(log_random_variance_multiplier,
                       log_residual_variance_multiplier))) ||
      max(abs(c(log_random_variance_multiplier,
                log_residual_variance_multiplier))) > log(1e6)) {
    stop("variance multiplier exceeded the predeclared numerical envelope.",
         call. = FALSE)
  }
  random_variance_multiplier <- exp(log_random_variance_multiplier)
  residual_variance_multiplier <- exp(log_residual_variance_multiplier)
  omega_root <- t(chol(bjm_screen_raw_event_time_protocol$G0))
  random_effect <- t(vapply(seq_len(n), function(i) {
    sqrt(random_variance_multiplier[i]) *
      drop(omega_root %*% latent_b[i, ])
  }, numeric(2L)))

  max_visits <- floor(censor$upper /
    bjm_screen_raw_event_time_protocol$visit_gap) + 1L
  innovation <- .bjm_screen_stream_eval(
    streams$residual, matrix(stats::rnorm(n * max_visits), nrow = n)
  )
  residual_variance <-
    bjm_screen_raw_event_time_protocol$sigma_e0_squared *
    residual_variance_multiplier

  ids <- sprintf("s%06d", seq_len(n))
  rows <- vector("list", n)
  beta <- bjm_screen_raw_event_time_protocol
  for (i in seq_len(n)) {
    measurement_time <- seq(
      0, T[i], by = bjm_screen_raw_event_time_protocol$visit_gap
    )
    constant_mean <- beta$beta_0 + beta$beta_V[["V1"]] * V[i, "V1"] +
      beta$beta_V[["V2"]] * V[i, "V2"] + beta$beta_t * measurement_time
    raw_event_level <- coefficients[["nu0"]] * tilde_T[i]
    raw_event_trajectory <- coefficients[["nu1"]] * tilde_T[i] *
      measurement_time
    true_mean <- constant_mean + raw_event_level + raw_event_trajectory
    y <- true_mean + random_effect[i, 1L] +
      random_effect[i, 2L] * measurement_time +
      sqrt(residual_variance[i]) * innovation[i, seq_along(measurement_time)]
    if (any(!is.finite(y))) {
      stop("non-finite marker value generated.", call. = FALSE)
    }
    rows[[i]] <- data.table::data.table(
      subject_id = ids[i], t = measurement_time, Y = y,
      T = T[i], Delta = Delta[i], tilde_T = tilde_T[i], C = C[i],
      V1 = V[i, "V1"], V2 = V[i, "V2"], true_mean = true_mean,
      constant_mean = constant_mean,
      raw_event_level = raw_event_level,
      raw_event_trajectory = raw_event_trajectory,
      random_intercept = random_effect[i, 1L],
      random_slope = random_effect[i, 2L],
      random_variance_multiplier = random_variance_multiplier[i],
      residual_variance = residual_variance[i],
      residual_variance_multiplier = residual_variance_multiplier[i]
    )
  }
  long <- data.table::rbindlist(rows)
  subject <- data.table::data.table(
    subject_id = ids, T = T, Delta = Delta, tilde_T = tilde_T, C = C,
    V1 = V[, "V1"], V2 = V[, "V2"],
    latent_b0 = latent_b[, 1L], latent_b1 = latent_b[, 2L],
    random_intercept = random_effect[, 1L],
    random_slope = random_effect[, 2L],
    random_variance_multiplier = random_variance_multiplier,
    residual_variance = residual_variance,
    residual_variance_multiplier = residual_variance_multiplier
  )
  prepared <- bjm_screen_prepare(
    as.data.frame(long), baseline = c("V1", "V2"),
    standardize_baseline = TRUE, standardize_value = TRUE
  )
  list(
    protocol = bjm_screen_raw_event_time_protocol,
    config = list(
      n = n, replication = replication, censoring = censoring,
      censoring_contract = censor,
      cohort_seed = event_process$cohort_seed,
      stream_names = event_process$stream_names,
      raw_coefficients = coefficients,
      raw_event_time_transform = "identity"
    ),
    subject = subject, long = long, prepared = prepared,
    actual_censoring = mean(Delta == 0L)
  )
}
