biomarker_model_fixture <- function(random = "RI", effect = 1) {
  set.seed(231)
  raw <- expand.grid(id = 1:30, visit = c(0, .5, 1, 3))
  raw$fup <- 4 + raw$id / 10
  raw$event <- as.integer(raw$id %% 3 != 0)
  raw$m1 <- rnorm(nrow(raw)); raw$m2 <- exp(rnorm(nrow(raw)))
  data <- sbjm_prepare(raw, id = "id", time = "visit", event_time = "fup",
    event = "event", markers = c("m1", "m2"), format = "wide",
    transform = c(m2 = "log"))
  basis <- splineBJM:::sbjm_basis_maker(c(0, 6), df = 4L)
  u <- seq(0, 6, length.out = 4L)
  coefficients <- cbind(1 + effect * u / 4, -1 + effect * u / 5,
    rep(.2, 4), rep(.1, 4))
  theta <- solve(basis(u), coefficients)
  fit <- list(tau = 6, K = 2L, p = 0L, random = random, df = 4L,
    nD = 16L, nE = 4L, Bfun = basis,
    theta = c(theta, coefficients[4, ]),
    omega = if (random == "RI") list(family = "HCS", sd = c(.7, .9), rho = .4) else
      list(family = "IND", sd = c(.7, .15, .9, .2)),
    residual = list(family = "MARKER_DIAG", variance = c(.3, .4)))
  subject <- splineBJM:::sbjm_subject_table(data$data,
    unique(as.character(data$data$subject_id)), data$baseline)
  survival <- splineBJM:::sbjm_fit_survival(subject, data$baseline)
  structure(list(fit = fit, data = data, recipe = data$recipe,
    survival = survival), class = "spline_bjm")
}

test_that("future Gaussian components match independent dense conditioning", {
  for (random in c("RI", "RIS")) {
    object <- biomarker_model_fixture(random)
    if (random == "RIS") {
      object$fit$omega_trend <- list(slope = c(.02, -.01), block_size = 2L)
      object$fit$residual_trend <- list(slope = c(-.01, .02))
      object$fit$tail_covariance_u <- 6
    }
    data <- object$data
    data$data <- data$data[as.character(data$data$subject_id) == "1", ]
    out <- sbjm_predict_biomarker(object, data, landmark = 1, horizon = 4,
      scale = "model", step = .5)
    kernel <- splineBJM:::.sbjm_prediction_kernel(object$fit)
    sd <- splineBJM:::sbjm_subject_data(data$data, "1", data$markers, data$baseline, cutoff = 1)[[1]]
    Z <- kernel$random_design(sd)
    X <- splineBJM:::sbjm_X_tail(sd, 2L, 0L)
    future <- list(y = c(0, 0), mk = 1:2, t = c(5, 5), x = numeric())
    Zf <- kernel$random_design(future)
    Xf <- splineBJM:::sbjm_X_tail(future, 2L, 0L)
    for (j in unique(out$components$component)) {
      d <- out$components[out$components$component == j, ]
      u <- d$event_time[1]
      state <- kernel$component_state(if (is.finite(u)) u else NA_real_,
        if (is.finite(u)) "finite" else "tail")
      beta <- if (is.finite(u)) drop(crossprod(matrix(object$fit$theta[1:16], 4),
        as.numeric(object$fit$Bfun(u)))) else object$fit$theta[17:20]
      V <- Z %*% state$Omega %*% t(Z) + diag(state$variance[sd$mk])
      cross <- Zf %*% state$Omega %*% t(Z)
      expected_mean <- drop(Xf %*% beta + cross %*% solve(V, sd$y - X %*% beta))
      expected_variance <- diag(Zf %*% state$Omega %*% t(Zf) -
        cross %*% solve(V, t(cross))) + state$variance
      expect_equal(d$mean, expected_mean, tolerance = 1e-11)
      expect_equal(d$sd^2, expected_variance, tolerance = 1e-11)
    }
    latent <- sbjm_predict_biomarker(object, data, landmark = 1, horizon = 4,
      scale = "model", target = "latent", step = .5)
    expect_equal(latent$components$mean, out$components$mean, tolerance = 0)
    expect_true(all(latent$components$sd < out$components$sd))
  }
})

test_that("future conditioning restricts support without leaking future outcomes", {
  object <- biomarker_model_fixture()
  data <- object$data
  data$data <- data$data[as.character(data$data$subject_id) %in% c("1", "2"), ]
  future <- sbjm_predict_biomarker(object, data, landmark = 1, horizon = 4)
  landmark <- sbjm_predict_biomarker(object, data, landmark = 1, horizon = 4,
    conditioning = "landmark")
  expect_true(all(future$components$interval_left >= 5))
  for (d in splineBJM:::.sbjm_biomarker_groups(future)) {
    expect_equal(sum(d$weight), 1, tolerance = 1e-14)
    old <- subset(landmark$components, subject_id == d$subject_id[1] &
      marker == d$marker[1] & interval_left >= 5)
    expect_equal(d$weight, old$weight / sum(old$weight), tolerance = 1e-14)
  }
  changed <- data
  changed$data <- data.table::copy(data$data)
  changed$data$y[changed$data$time > 1] <- 100
  changed$data$fup_time <- 1.1
  changed$data$evt <- 1
  again <- sbjm_predict_biomarker(object, changed, landmark = 1, horizon = 4)
  expect_identical(again$components, future$components)
  tail <- sbjm_predict_biomarker(object, data, landmark = 1, horizon = 5)
  expect_true(all(is.infinite(tail$components$event_time)))
  expect_true(all(tail$components$weight == 1))
})

test_that("density integrates and response summaries respect transformations", {
  object <- biomarker_model_fixture(effect = 0)
  object$data$data <- object$data$data[as.character(object$data$data$subject_id) == "1", ]
  x <- sbjm_predict_biomarker(object, landmark = 1, horizon = 4)
  y <- sbjm_predict_biomarker(object, landmark = 1, horizon = 4, conditioning = "landmark")
  expect_equal(summary(x)$estimate, summary(y)$estimate, tolerance = 1e-12)
  for (d in splineBJM:::.sbjm_biomarker_groups(x)) {
    dist <- splineBJM:::.sbjm_biomarker_distribution(d, x)
    expect_equal(integrate(function(v) exp(dist$logdensity(v)),
      if (d$marker[1] == "m1") -Inf else 0, Inf)$value, 1, tolerance = 1e-7)
    q <- dist$quantile(c(.025, .5, .975))
    expect_equal(dist$cdf(q), c(.025, .5, .975), tolerance = 1e-9)
    mu <- x$recipe$marker_center[[d$marker[1]]] +
      x$recipe$marker_scale[[d$marker[1]]] * d$mean[1]
    variance <- (x$recipe$marker_scale[[d$marker[1]]] * d$sd[1])^2
    expect_equal(dist$mean, if (d$marker[1] == "m1") mu else exp(mu + variance / 2),
      tolerance = 1e-12)
    expect_equal(dist$mode(), if (d$marker[1] == "m1") mu else exp(mu - variance),
      tolerance = 1e-7)
  }
  expect_equal(nrow(as.data.frame(x, values = c(1, 2))), 4L)
})

test_that("mixture mode searches all peaks instead of averaging component modes", {
  d <- data.frame(marker = "m", weight = c(.8, .2), mean = c(-3, 3), sd = c(1, .1))
  x <- list(scale = "model")
  dist <- splineBJM:::.sbjm_biomarker_distribution(d, x)
  expect_equal(dist$mode(), 3, tolerance = 1e-5)
  expect_lt(dist$mean, 0)
})

test_that("zero future support and invalid forecast times fail explicitly", {
  object <- biomarker_model_fixture()
  expect_error(sbjm_predict_biomarker(object, landmark = 1, horizon = 6), "tau")
  expect_error(sbjm_predict_biomarker(object, landmark = 1, horizon = 1, markers = "no"), "unknown")
  testthat::local_mocked_bindings(sbjm_surv = function(object, subject, times, ...) {
    matrix(0, nrow(subject), length(times))
  }, .package = "splineBJM")
  expect_error(sbjm_predict_biomarker(object, landmark = 1, horizon = 1), "zero posterior")
})

test_that("a fitted model without baseline covariates supports biomarker prediction", {
  raw <- sbjm_fixture(48L)$wide
  data <- sbjm_prepare(raw, id = "id", time = "visit", event_time = "fup",
    event = "event", format = "wide", markers = "m1")
  object <- sbjm_fit(data, tau = 6, df = 4L, smoothing = "fixed", maxit = 3L)
  expect_length(object$baseline_labels, 0L)
  prospective <- raw[raw$id %in% 1:2 & raw$visit <= .5, ]
  prospective$fup <- NULL; prospective$event <- NULL
  out <- sbjm_predict_biomarker(object, prospective, landmark = .5, horizon = 1)
  expect_s3_class(out, "sbjm_biomarker_prediction")
  expect_true(all(is.finite(summary(out)$estimate)))
  expect_output(print(out), "pointwise densities")
})

test_that("state predictions use all history and interpret marker scales consistently", {
  f <- biomarker_model_fixture("RIS")
  d <- f$data
  d$data <- d$data[d$data$subject_id %in% c("1", "2"), ]
  # No target marker before the landmark for one participant.
  d$data <- d$data[!(d$data$subject_id == "1" & d$data$oc == "m2" & d$data$time <= 1), ]
  a <- list(object = f, newdata = d, landmark = 1, horizon = c(3, 5))
  calc <- function(cuts, ...) do.call(sbjm_predict_states, c(a, list(cutoffs = cuts, ...)))
  all <- calc(list(m1 = 0, m2 = c(1, 2)))
  single <- calc(list(m2 = c(1, 2)))
  b <- as.data.frame(single)
  expect_equal(all$probabilities$probability[all$probabilities$marker == "m2"], b$probability)
  expect_equal(calc(list(m2 = log(c(1, 2))), scale = "transformed")$probabilities$probability, b$probability)
  zcuts <- (log(c(1, 2)) - f$recipe$marker_center[["m2"]]) / f$recipe$marker_scale[["m2"]]
  expect_equal(calc(list(m2 = zcuts), scale = "model")$probabilities$probability, b$probability)
  binned <- subset(b, subject_id == "1" & horizon == 3)
  coarser <- subset(calc(list(m2 = 2))$probabilities, subject_id == "1" & horizon == 3)
  expect_equal(sum(binned$probability[2:3]), coarser$probability[2])
  risk <- as.data.frame(do.call(stats::predict, a))
  one <- calc(list(m2 = numeric()))$probabilities
  expect_equal(one$probability[one$state == "event"], risk$risk)
  expect_equal(one$probability[one$state == "event_free"], 1 - risk$risk)
  expect_error(calc(list(other = 3)), "marker")
  expect_error(calc(list(m1 = c(2, 1))), "increasing")
  expect_error(calc(list(m2 = 0)), "domain")
  truncated <- d
  truncated$data <- truncated$data[truncated$data$time <= 1, ]
  expect_equal(sbjm_predict_states(f, truncated, 1, c(3, 5), list(m2 = c(1, 2)))$probabilities, b)
  empty <- d
  empty$data <- empty$data[empty$data$time > 1, ]
  expect_error(sbjm_predict_states(f, empty, 1, 3, list(m2 = 1)), "no marker history")
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  expect_invisible(plot(all, subject_id = "1"))
})

test_that("training cutoffs and transformed-unit ranges generalize to power recipes", {
  f <- biomarker_model_fixture()
  # With the same model-space data, changing the recorded transformation affects
  # which response inverses can be used, not transformed-scale probabilities.
  for (kind in c("sqrt", "power", "log1p")) {
    f$recipe$transform$m1 <- list(name = kind)
    f$data$recipe <- f$recipe
    d <- f$data
    d$data <- d$data[d$data$subject_id == "1", ]
    tt <- sbjm_predict_states(f, d, 1, 4, list(m1 = 0), scale = "transformed")
    if (kind == "log1p") {
      expect_equal(sbjm_predict_states(f, d, 1, 4, list(m1 = 0))$probabilities$probability,
                   tt$probabilities$probability)
    } else {
      expect_error(sbjm_predict_states(f, d, 1, 4, list(m1 = 0)), "transformed or model")
    }
    tr <- sbjm_predict_states(f, d, 1, 4, markers = "m1", scale = "transformed")
    vals <- f$data$data$y[f$data$data$oc == "m1"] * f$recipe$marker_scale[["m1"]] +
      f$recipe$marker_center[["m1"]]
    expect_equal(tr$cutoffs$m1, unname(quantile(vals, c(.25, .5, .75))))
  }
})
