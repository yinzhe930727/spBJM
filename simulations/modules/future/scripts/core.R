# The fitted biomarker distribution uses the whole event-time range.
source("scripts/common.R")
use_library("full_support")
out <- normalizePath("modules/future")

source(file.path(out, "source/original_study_core.R"))
stopifnot(as.character(packageVersion("splineBJM")) == "0.1.16.9001")
# Interactive defaults. The study starts fitting at 256 nodes and allows
# refinement to 512 and 1,024. Predictions have a separate refinement check.
fb_config$quad_order <- 128L
fb_config$prediction_order <- 256L

fb_fit <- function(generated, cfg = fb_config) {
  train <- generated$raw
  center <- mean(generated$subjects$V)
  scale <- sd(generated$subjects$V)
  train$V <- (train$V - center) / scale
  d <- sbjm_prepare(train,
    format = "wide", markers = "marker", id = "id", time = "visit",
    event_time = "followup", event = "event", baseline = ~V
  )
  fit <- sbjm_fit(d,
    lts = FALSE, tau = NULL, survival_model = "weibull",
    mean_extrapolation = "linear", random = "RIS", covariance = "IND", sharing = "shared",
    covariance_time = "constant", residual = "marker", df = cfg$df, quad_order = cfg$quad_order,
    lambda = cfg$lambda, smoothing = "hfs", maxit = cfg$maxit, tol = cfg$tol, hfs_maxit = cfg$hfs_maxit
  )
  fit$simulation_baseline_transform <- c(center = center, scale = scale)
  stopifnot(
    identical(fit$specification$lts, FALSE), is.null(fit$fit$tau),
    length(fit$fit$theta) == fit$fit$nD
  )
  fit
}
fb_predictions <- function(fit, cfg = fb_config, order = cfg$prediction_order) {
  history <- fb_history_data(cfg)
  tx <- fit$simulation_baseline_transform
  history$V <- (history$V - tx[["center"]]) / tx[["scale"]]
  p <- sbjm_predict_biomarker(fit, history,
    landmark = cfg$landmark,
    horizon = cfg$future - cfg$landmark, target = "measurement", conditioning = "future",
    scale = "response", quad_order = order
  )
  lapply(cfg$future, function(tt) {
    d <- p$components[abs(p$components$time - tt) < 1e-10, ]
    center <- p$recipe$marker_center[["marker"]]
    scale <- p$recipe$marker_scale[["marker"]]
    fb_normal_mixture(d$weight, center + scale * d$mean, scale * d$sd, cfg$y_grid)
  })
}
nl_run <- function(n, a, replicate, seed, cfg = fb_config, save_fit = FALSE) {
  ans <- fb_run_one(n, a, replicate, "original", seed, cfg, save_fit = TRUE)
  if (!is.null(ans$fit)) {
    f <- ans$fit$fit
    ans$diagnostics$quadrature_ok <- isTRUE(f$quadrature_ok)
    ans$diagnostics$weibull_shape <- ans$fit$survival$shape
    ans$diagnostics$no_lts_coefficient_count <- length(f$theta)
    ans$diagnostics$basis_upper <- f$basis_boundary[2]
    ans$diagnostics$basis_upper_gap <- NULL
    ans$quadrature <- f$quadrature
  }
  if (!save_fit) ans$fit <- NULL
  ans
}
