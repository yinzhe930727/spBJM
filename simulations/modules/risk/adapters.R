# In Section 4.1 the x2 coefficient for marker 1 is 3.608 + 2.392u.
# The original generator used twice the cubic coefficient for x1 instead.
# Add the difference times x2 to both the response and its true mean.
# This leaves all random effects and errors unchanged. Here u is event time.
beta2_x2 <- function(u) 3.608 + 2.392 * as.numeric(u)
g_x1 <- function(u) (u - 35) * (u - 32) * (u - 1) / 500 + 3

observed_only <- function(simulation) {
  list(
    config = simulation$config[intersect(
      names(simulation$config),
      c("n", "K", "markers", "tau", "baseline")
    )], seed = simulation$seed,
    subject = copy(simulation$subject[, c("subject_id", "fup_time", "evt", "x1", "x2"), with = FALSE]),
    long = copy(simulation$long[, c("subject_id", "oc", "time", "y", "fup_time", "evt", "x1", "x2"), with = FALSE])
  )
}

prediction_affine_transform <- function(original) {
  changed <- copy(original)
  d <- original$long
  ii <- which(d$oc == "m1")
  shift <- d$x2[ii] * (beta2_x2(d$true_event_time[ii]) - 2 * g_x1(d$true_event_time[ii]))
  changed$long[ii, y := d$y[ii] + shift]
  changed$long[ii, true_mean := d$true_mean[ii] + shift]
  changed$truth$historical_marker_specs <- original$truth$marker_specs
  changed$truth$marker_specs$m1$mu2 <- NULL
  changed$truth$marker_specs$m1$beta <- NULL
  changed$truth$marker_specs$m1$baseline_functions <- list(x1 = "(u-35)*(u-32)*(u-1)/500+3", x2 = "3.608+2.392*u")
  unchanged <- setdiff(names(d), c("y", "true_mean"))
  stopifnot(
    identical(as.data.frame(original$subject), as.data.frame(changed$subject)),
    identical(as.data.frame(d[, ..unchanged]), as.data.frame(changed$long[, ..unchanged])),
    identical(as.data.frame(d[oc != "m1"]), as.data.frame(changed$long[oc != "m1"])),
    identical(original$config, changed$config), identical(original$seed, changed$seed),
    identical(original$truth$base_omega, changed$truth$base_omega),
    identical(original$truth$base_residual, changed$truth$base_residual)
  )
  u <- d$true_event_time[ii]
  t <- d$time[ii]
  direct <- (u - 20) * (u + 20) * (u - 50) / 200 + (u + 20) * (u - 20)^2 * t / 200 + 10 +
    g_x1(u) * d$x1[ii] + beta2_x2(u) * d$x2[ii]
  err <- c(
    changed$long$true_mean[ii] - direct,
    (changed$long$y[ii] - changed$long$true_mean[ii]) - (d$y[ii] - d$true_mean[ii])
  )
  scale <- rep(pmax(1, abs(d$y[ii]), abs(d$true_mean[ii]), abs(direct)), 2)
  scaled <- max(abs(err) / scale)
  stopifnot(scaled <= 1e-12)
  list(simulation = changed, max_scaled_error = scaled, max_absolute_error = max(abs(err)))
}
