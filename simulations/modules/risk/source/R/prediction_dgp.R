## Generate the paired one- and five-marker cohorts in Section 4.1.
## Fitting and evaluation remain in separate source files.

`%||%` <- function(x, y) if (is.null(x) || !length(x)) y else x

r38_protocol <- list(
  id = "spline_bjm_v1.5_dual_increasing_prediction_r63",
  package = "splineBJM",
  package_version = "0.1.2.9001",
  package_sha256 =
    "fdbe89ea6356913bc8b93980444479425e8b33bfae01a48893f297c4fac4a7ee",
  truth_label = "DT2",
  event_time_variable = "Ttilde=true_event_time",
  event_time_units = "original raw event-time units",
  event_time_center = 0,
  event_time_scale = 1,
  tau = 12,
  K = 5L,
  markers = paste0("m", 1:5),
  baseline = c("x1", "x2"),
  prediction_n_train = 2000L,
  prediction_n_test = 1000L,
  prediction_replications = 100L,
  landmarks = c(3, 5),
  horizons = c(1, 2, 3),
  visit_gap = 0.30,
  censor_interval = c(2, 13),
  primary_evaluator = "external marginal IPCW",
  secondary_evaluator = "tdROC",
  minimum_spline_qualified = 95L,
  minimum_landmark_qualified = 100L,
  minimum_jmbayes2_qualified = 95L,
  gamma = log(2) / 12,
  delta = log(2) / 12,
  df = 9L,
  hfs_maxit = 160L,
  reference_layout =
    "Simulation Results.pdf page 5: method boxplots by landmark and horizon"
)

r38_set_K <- function(K) {
  K <- as.integer(K)
  if (!K %in% c(1L, 5L)) stop("K must be 1 or 5")
  r38_protocol$K <<- K
  r38_protocol$markers <<- paste0("m", seq_len(K))
  invisible(r38_protocol)
}

r38_truth_contracts <- function() {
  data.frame(
    truth_label = "DT2",
    omega_time = "log-linear increasing",
    residual_time = "log-linear increasing",
    gamma = r38_protocol$gamma,
    delta = r38_protocol$delta,
    centered = FALSE,
    scaled = FALSE,
    stringsAsFactors = FALSE
  )
}

r38_truth_metadata <- function(truth_label = "DT2") {
  truth_label <- toupper(truth_label)
  if (!identical(truth_label, "DT2")) {
    stop("R67 prediction scope contains only dual-increasing truth DT2")
  }
  list(
    truth_label = "DT2",
    omega_time = "log-linear increasing",
    residual_time = "log-linear increasing",
    gamma = r38_protocol$gamma,
    delta = rep(r38_protocol$delta, r38_protocol$K),
    centered = FALSE,
    scaled = FALSE,
    slope_units = "per original raw Ttilde unit",
    event_time_variable = r38_protocol$event_time_variable
  )
}

r38_config <- function(n, split = c("train", "test"), censor = TRUE,
                       K = r38_protocol$K) {
  split <- match.arg(split)
  n <- as.integer(n)
  if (length(n) != 1L || is.na(n) || n < 1L) stop("n must be positive")
  list(
    protocol = r38_protocol$id,
    truth = r38_truth_metadata(),
    split = split,
    n = n,
    nominal_n = if (split == "train") {
      r38_protocol$prediction_n_train
    } else r38_protocol$prediction_n_test,
    K = as.integer(K),
    markers = paste0("m", seq_len(as.integer(K))),
    baseline = r38_protocol$baseline,
    baseline_scale = c(5, 10),
    survival = list(lambda = 0.01, shape = 2.5, beta = c(-0.1, 0.1)),
    censor = isTRUE(censor),
    censor_interval = r38_protocol$censor_interval,
    visit_gap = r38_protocol$visit_gap,
    tau = r38_protocol$tau
  )
}

r38_seed <- function(replication, split = c("train", "test")) {
  split <- match.arg(split)
  replication <- as.integer(replication)
  if (length(replication) != 1L || is.na(replication) || replication < 1L) {
    stop("replication must be a positive integer")
  }
  offset <- if (split == "train") 31L else 67L
  as.integer((2026083800 + 100L * replication + offset) %% 2147483000 + 1L)
}

r38_mu1 <- function(time, event_time, option) {
  switch(option,
    beta1 = 10 * (time / 4 * exp(-(0.5 * time^2 + event_time^2) / 100)) + 10,
    beta2 = 5 * (sin(2 * time / 5) - sin(event_time / 2)),
    beta3 = 10 * cos((time^2 + event_time^2) / 100),
    beta4 = (event_time - 20) * (event_time + 20) *
      (event_time - 50) / 200 +
      (event_time + 20) * (event_time - 20)^2 * time / 200 + 10,
    beta5 = 20 + 5 * time,
    stop("Unknown longitudinal mean option: ", option)
  )
}

r38_mu2 <- function(event_time, option) {
  switch(option,
    sin = 10 * sin(event_time / 5),
    log = 10 * log(event_time + 1),
    cubic = (event_time - 35) * (event_time - 32) *
      (event_time - 1) / 500 + 3,
    constant = rep(3.5, length(event_time)),
    linear = 0.5 * event_time,
    stop("Unknown baseline mean option: ", option)
  )
}

r38_marker_specs <- function() {
  list(
    m1 = list(mu1 = "beta4", mu2 = "cubic", beta = c(1.0, 2.0)),
    m2 = list(mu1 = "beta5", mu2 = "linear", beta = c(0.5, 1.5)),
    m3 = list(mu1 = "beta2", mu2 = "sin", beta = c(-0.5, 1.0)),
    m4 = list(mu1 = "beta3", mu2 = "log", beta = c(0.8, 1.2)),
    m5 = list(mu1 = "beta1", mu2 = "constant", beta = c(0.5, -1.0))
  )
}

r38_base_omega <- function(K = r38_protocol$K) {
  K <- as.integer(K)
  sd_intercept <- c(5.0, 5.5, 4.5, 5.0, 5.0)[seq_len(K)]
  sd_slope <- c(0.8, 0.9, 0.7, 0.8, 0.8)[seq_len(K)]
  correlation_intercept <- matrix(0.30, K, K)
  correlation_slope <- matrix(0.30, K, K)
  diag(correlation_intercept) <- 1
  diag(correlation_slope) <- 1
  sigma_intercept <- diag(sd_intercept) %*% correlation_intercept %*%
    diag(sd_intercept)
  sigma_slope <- diag(sd_slope) %*% correlation_slope %*% diag(sd_slope)
  cross <- diag(0.20 * sd_intercept * sd_slope, K)
  blocked <- rbind(
    cbind(sigma_intercept, cross),
    cbind(t(cross), sigma_slope)
  )
  interleaved <- as.vector(rbind(seq_len(K), K + seq_len(K)))
  blocked[interleaved, interleaved, drop = FALSE]
}

r38_base_residual <- function(K = r38_protocol$K) {
  c(50, 36, 49, 64, 25)[seq_len(as.integer(K))]
}

r38_draw_mvn <- function(covariance, n) {
  value <- MASS::mvrnorm(
    as.integer(n), mu = numeric(nrow(covariance)), Sigma = covariance
  )
  matrix(value, nrow = as.integer(n), ncol = nrow(covariance))
}

r38_generate <- function(config, seed) {
  stopifnot(
    is.list(config), config$n >= 1L, config$K %in% c(1L, 5L),
    identical(config$markers, paste0("m", seq_len(config$K))),
    identical(config$baseline, c("x1", "x2")),
    !isTRUE(config$truth$centered), !isTRUE(config$truth$scaled),
    identical(config$truth$gamma, r38_protocol$gamma),
    all(config$truth$delta == r38_protocol$delta)
  )
  set.seed(as.integer(seed))
  n <- config$n
  K <- config$K
  ids <- sprintf("s%06d", seq_len(n))
  x1 <- stats::runif(n, 0, config$baseline_scale[1L])
  x2 <- stats::runif(n, 0, config$baseline_scale[2L])
  X <- cbind(x1 = x1, x2 = x2)
  linear_predictor <- drop(X %*% config$survival$beta)
  Ttilde <- (-log(stats::runif(n)) /
    (config$survival$lambda * exp(linear_predictor)))^
    (1 / config$survival$shape)
  censor_time <- if (isTRUE(config$censor)) {
    stats::runif(n, config$censor_interval[1L], config$censor_interval[2L])
  } else rep(Inf, n)
  fup_time <- pmin(Ttilde, censor_time)
  evt <- as.integer(Ttilde <= censor_time)

  random_effects <- r38_draw_mvn(r38_base_omega(K), n)
  omega_multiplier <- exp(config$truth$gamma * Ttilde)
  random_effects <- random_effects * sqrt(omega_multiplier)
  colnames(random_effects) <- unlist(lapply(
    config$markers, function(marker) paste0(c("b0_", "b1_"), marker)
  ))
  subject <- data.table::data.table(
    subject_id = ids,
    fup_time = fup_time,
    evt = evt,
    true_event_time = Ttilde,
    censor_time = censor_time,
    x1 = x1,
    x2 = x2,
    truth_label = "DT2",
    gamma = config$truth$gamma,
    delta = config$truth$delta[1L],
    omega_multiplier = omega_multiplier,
    residual_multiplier = exp(config$truth$delta[1L] * Ttilde)
  )

  residual <- r38_base_residual(K)
  specs <- r38_marker_specs()
  rows <- vector("list", n * K)
  block_index <- 0L
  for (i in seq_len(n)) {
    visits <- seq(0, fup_time[i], by = config$visit_gap)
    if (!length(visits)) visits <- 0
    for (k in seq_len(K)) {
      block_index <- block_index + 1L
      spec <- specs[[config$markers[k]]]
      mean_curve <- r38_mu1(visits, Ttilde[i], spec$mu1) +
        r38_mu2(Ttilde[i], spec$mu2) * sum(X[i, ] * spec$beta)
      b0 <- random_effects[i, 2L * k - 1L]
      b1 <- random_effects[i, 2L * k]
      residual_variance <- residual[k] *
        exp(config$truth$delta[k] * Ttilde[i])
      rows[[block_index]] <- data.table::data.table(
        subject_id = ids[i],
        oc = config$markers[k],
        time = visits,
        y = mean_curve + b0 + b1 * visits +
          stats::rnorm(length(visits), sd = sqrt(residual_variance)),
        fup_time = fup_time[i],
        evt = evt[i],
        x1 = x1[i],
        x2 = x2[i],
        true_event_time = Ttilde[i],
        censor_time = censor_time[i],
        true_mean = mean_curve,
        random_intercept = b0,
        random_slope = b1,
        residual_variance = residual_variance,
        truth_label = "DT2",
        gamma = config$truth$gamma,
        delta = config$truth$delta[k]
      )
    }
  }
  long <- data.table::rbindlist(rows, use.names = TRUE)
  data.table::setorder(long, subject_id, time, oc)
  output <- list(
    protocol = r38_protocol,
    config = config,
    seed = as.integer(seed),
    subject = subject,
    long = long,
    truth = list(
      contract = config$truth,
      marker_specs = specs,
      base_omega = r38_base_omega(K),
      base_residual = residual
    )
  )
  r38_validate_simulation(output)
  output
}

r38_validate_simulation <- function(simulation) {
  long <- simulation$long
  subject <- simulation$subject
  required <- c(
    "subject_id", "oc", "time", "y", "fup_time", "evt", "x1", "x2",
    "true_event_time", "truth_label", "gamma", "delta"
  )
  stopifnot(
    all(required %in% names(long)),
    nrow(subject) == simulation$config$n,
    length(unique(long$subject_id)) == nrow(subject),
    identical(sort(unique(long$oc)), simulation$config$markers),
    all(table(long$subject_id, long$oc) > 0L),
    all(is.finite(long$y)),
    all(long$time <= long$fup_time + 1e-12),
    all(long$gamma == r38_protocol$gamma),
    all(long$delta == r38_protocol$delta),
    identical(dim(simulation$truth$base_omega),
              c(2L * simulation$config$K, 2L * simulation$config$K)),
    min(eigen(simulation$truth$base_omega, symmetric = TRUE,
              only.values = TRUE)$values) > 0,
    length(simulation$truth$base_residual) == simulation$config$K
  )
  invisible(TRUE)
}

r38_subset_markers <- function(simulation, K) {
  K <- as.integer(K)
  if (!K %in% c(1L, 5L)) stop("K must be 1 or 5")
  if (K == simulation$config$K) return(simulation)
  if (simulation$config$K != 5L || K != 1L) {
    stop("Only the paired K=5 to K=1 subset is supported")
  }
  keep <- "m1"
  output <- simulation
  output$config$K <- 1L
  output$config$markers <- keep
  output$config$truth$delta <- output$config$truth$delta[1L]
  output$long <- simulation$long[oc == keep]
  output$truth$marker_specs <- simulation$truth$marker_specs[keep]
  output$truth$base_omega <- simulation$truth$base_omega[1:2, 1:2,
    drop = FALSE]
  output$truth$base_residual <- simulation$truth$base_residual[1L]
  r38_set_K(1L)
  r38_validate_simulation(output)
  output
}

r38_pairing_signature <- function(simulation) {
  list(
    subject = simulation$subject[, .(
      subject_id, fup_time, evt, true_event_time, censor_time, x1, x2
    )],
    marker_counts = table(simulation$long$oc),
    first_rows = simulation$long[seq_len(min(100L, .N)), .(
      subject_id, oc, time, y, true_mean
    )]
  )
}
