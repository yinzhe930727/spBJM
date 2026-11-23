test_that("constant and log-linear specifications control both trends", {
  data <- prepare_fixture(36L)
  constant <- sbjm_fit(
    data, tau = 6, smoothing = "fixed", maxit = 1L, n_int = 2L, df = 4L
  )
  varying <- sbjm_fit(
    data, tau = 6, covariance_time = "log-linear", sharing = "separate",
    smoothing = "fixed", maxit = 1L, n_int = 2L, df = 4L
  )
  expect_null(constant$fit$omega_trend)
  expect_null(constant$fit$residual_trend)
  expect_null(constant$fit$tail_covariance_u)
  expect_null(constant$fit$tail_residual_u)
  expect_identical(constant$fit$hfs_stop_reason, "fixed_smoothing")
  expect_length(varying$fit$omega_trend$slope, 2L)
  expect_identical(varying$fit$omega_trend$block_size, 1L)
  expect_length(varying$fit$residual_trend$slope, 2L)
  expect_equal(varying$fit$omega_trend$limit, 100)
  expect_equal(varying$fit$residual_trend$limit, 100)
  expect_identical(varying$fit$hfs_stop_reason, "fixed_smoothing")
  expect_identical(constant$fit$attempted_iterations,
                   constant$fit$iterations)
  expect_identical(varying$fit$attempted_iterations,
                   varying$fit$iterations)
  expect_identical(varying$fit$tail_covariance_u, 6)
  expect_identical(varying$fit$tail_residual_u, 6)
  expect_identical(varying$specification$sharing, "SEPARATE")
})

test_that("the omnibus null shares constant finite and LTS means", {
  fixture <- sbjm_fixture(24L)
  data <- sbjm_prepare(
    fixture$long, id = "id", time = "visit", event_time = "fup",
    event = "event", marker = "marker", value = "value", markers = "m1",
    baseline = ~ age_z + sex
  )
  ids <- unique(as.character(data$data$subject_id))
  subject <- splineBJM:::sbjm_subject_table(data$data, ids, data$baseline)
  survival <- splineBJM:::sbjm_fit_survival(subject, data$baseline)
  support <- splineBJM:::sbjm_support(subject, survival, 6, n_int = 2L)
  sdat <- splineBJM:::sbjm_subject_data(
    data$data, ids, data$markers, data$baseline
  )
  fit <- splineBJM:::.sbjm_fit_core(
    sdat, support, data$markers, data$baseline, 6, df = 4L,
    lambda = c(intercept = 0, time = 0, baseline = 0),
    smoothing = "fixed", maxit = 2L, random = "RI",
    omega = list(family = "HCS", sharing = "SHARED"),
    residual = list(family = "MARKER_DIAG", sharing = "SHARED"),
    mean_constraint = "constant_shared", verbose = FALSE
  )
  finite <- matrix(fit$theta[seq_len(fit$nD)], nrow = fit$df)
  tail <- fit$theta[fit$nD + seq_len(fit$nE)]
  expect_equal(finite, matrix(tail, fit$df, fit$nE, byrow = TRUE))
  expect_identical(fit$mean_constraint, "constant_shared")

  event_time <- unlist(lapply(support$nodes, `[[`, "u"))
  basis <- t(vapply(event_time, fit$Bfun, numeric(fit$df)))
  expect_equal(rowSums(basis), rep(1, nrow(basis)), tolerance = 1e-12)

  restriction <- matrix(0, fit$nD + 2L, fit$nD + fit$nE + 2L)
  for (j in seq_len(fit$nE)) {
    rows <- (j - 1L) * fit$df + seq_len(fit$df)
    restriction[cbind(rows, rows)] <- 1
    restriction[rows, fit$nD + j] <- -1
  }
  restriction[fit$nD + 1L, fit$nD + fit$nE + 1L] <- 1
  restriction[fit$nD + 2L, fit$nD + fit$nE + 2L] <- 1
  expect_identical(qr(restriction)$rank, fit$nE * fit$df + 2L)

  full_at_null <- splineBJM:::.sbjm_fit_core(
    sdat, support, data$markers, data$baseline, 6, df = 4L,
    lambda = c(intercept = 0, time = 0, baseline = 0),
    smoothing = "fixed", maxit = 0L, random = "RI",
    omega = list(
      family = "HCS", sharing = "SHARED", sd = fit$sb,
      trend = list(slope = 0)
    ),
    residual = list(
      family = "MARKER_DIAG", sharing = "SHARED", variance = fit$sig2,
      trend = list(slope = 0)
    ),
    mean_constraint = "none", theta_start = fit$theta, verbose = FALSE
  )
  expect_equal(full_at_null$loglik, fit$loglik, tolerance = 1e-12)

  custom_map <- matrix(0, fit$nD + fit$nE, 2L * fit$nE)
  for (j in seq_len(fit$nE)) {
    custom_map[(j - 1L) * fit$df + seq_len(fit$df), j] <- 1
    custom_map[fit$nD + j, fit$nE + j] <- 1
  }
  custom <- splineBJM:::.sbjm_fit_core(
    sdat, support, data$markers, data$baseline, 6, df = 4L,
    lambda = c(intercept = 0, time = 0, baseline = 0),
    smoothing = "fixed", maxit = 1L, random = "RI",
    omega = list(family = "HCS", sharing = "SHARED"),
    residual = list(family = "MARKER_DIAG", sharing = "SHARED"),
    mean_map = custom_map, verbose = FALSE
  )
  projection <- custom_map %*% solve(crossprod(custom_map),
                                     crossprod(custom_map, custom$theta))
  expect_equal(custom$theta, drop(projection), tolerance = 1e-12)
  expect_error(
    splineBJM:::.sbjm_fit_core(
      sdat, support, data$markers, data$baseline, 6, df = 4L,
      smoothing = "fixed", maxit = 0L,
      mean_map = custom_map[-1L, , drop = FALSE], verbose = FALSE
    ),
    "P-row matrix"
  )
})

test_that("every public covariance configuration is executable", {
  data <- prepare_fixture(24L)
  grid <- expand.grid(
    random = c("RI", "RIS"),
    covariance = c("IND", "HCS", "UN", "RR_DIAG"),
    sharing = c("shared", "separate"),
    covariance_time = c("constant", "log-linear"),
    stringsAsFactors = FALSE
  )
  for (row in seq_len(nrow(grid))) {
    specification <- grid[row, ]
    model <- sbjm_fit(
      data,
      tau = 6,
      random = specification$random,
      covariance = specification$covariance,
      sharing = specification$sharing,
      covariance_time = specification$covariance_time,
      rank = 1L,
      smoothing = "fixed",
      maxit = 1L,
      n_int = 2L,
      df = 4L
    )
    expect_s3_class(model, "spline_bjm")
    expect_true(is.finite(model$fit$loglik))
    expect_true(all(is.finite(model$fit$theta)))
    expect_silent(chol(model$fit$Omega))
    if (specification$covariance_time == "log-linear") {
      expect_length(model$fit$omega_trend$slope, length(data$markers))
      expect_length(model$fit$residual_trend$slope, length(data$markers))
    }
    if (specification$covariance_time == "log-linear" &&
        specification$sharing == "shared") {
      expect_equal(
        model$fit$Omega_lts_evaluated,
        splineBJM:::sbjm_Omega(
          model$fit$omega, u = 6, trend = model$fit$omega_trend
        )
      )
      expect_equal(
        model$fit$residual_variance_lts_evaluated,
        model$fit$residual$variance *
          exp(model$fit$residual_trend$slope * 6)
      )
    } else {
      expect_equal(model$fit$Omega_lts_evaluated, model$fit$Omega_lts)
      expect_equal(
        model$fit$residual_variance_lts_evaluated,
        model$fit$residual_lts$variance
      )
    }
  }
})

test_that("common residual trend is the intentional shared-slope option", {
  model <- sbjm_fit(
    prepare_fixture(24L), tau = 6, covariance_time = "log-linear",
    residual = "common", smoothing = "fixed", maxit = 1L,
    n_int = 2L, df = 4L
  )
  expect_length(model$fit$omega_trend$slope, length(model$data$markers))
  expect_length(model$fit$residual_trend$slope, 1L)
})

test_that("raw event times in large units remain numerically executable", {
  fixture <- sbjm_fixture(24L, 32L)
  fixture$long$visit <- 365 * fixture$long$visit
  fixture$long$fup <- 365 * fixture$long$fup
  data <- sbjm_prepare(
    fixture$long, id = "id", time = "visit", event_time = "fup",
    event = "event", marker = "marker", value = "value",
    markers = c("m1", "m2"), baseline = ~ age_z + sex,
    transform = c(m2 = "log")
  )
  expect_warning(model <- sbjm_fit(
    data, tau = 6 * 365, covariance_time = "log-linear",
    random = "RIS", covariance = "UN", smoothing = "fixed",
    maxit = 1L, n_int = 2L, df = 4L
  ), NA)
  expect_true(is.finite(model$fit$loglik))
  expect_true(all(is.finite(model$fit$omega_trend$slope)))
  expect_equal(model$fit$omega_trend$limit, 600 / (6 * 365))
})

test_that("HFS transactions commit or roll back synchronized states", {
  old_fit <- list(converged = TRUE, value = "old", trace = data.frame(i = 1:2))
  candidate <- list(
    converged = FALSE, value = "candidate", trace = data.frame(i = 1:3)
  )
  old_lambda <- c(intercept = 10, time = 10, baseline = 10)
  new_lambda <- c(intercept = 20, time = 30, baseline = 40)

  rollback <- splineBJM:::.sbjm_hfs_transaction(
    old_fit, old_lambda, candidate, new_lambda
  )
  expect_false(rollback$committed)
  expect_identical(rollback$fit, old_fit)
  expect_identical(rollback$lambda, old_lambda)
  expect_gt(
    splineBJM:::.sbjm_fixed_cycle_iterations(old_fit) +
      splineBJM:::.sbjm_fixed_cycle_iterations(candidate),
    splineBJM:::.sbjm_fixed_cycle_iterations(rollback$fit)
  )

  candidate$converged <- TRUE
  commit <- splineBJM:::.sbjm_hfs_transaction(
    old_fit, old_lambda, candidate, new_lambda
  )
  expect_true(commit$committed)
  expect_identical(commit$fit, candidate)
  expect_identical(commit$lambda, new_lambda)
})

test_that("marker-specific fixed smoothing uses three lambdas per outcome", {
  data <- prepare_fixture(24L)
  lambda <- matrix(
    c(1, 2, 3, 4, 5, 6), nrow = 2L,
    dimnames = list(
      data$markers, c("intercept", "time", "baseline")
    )
  )
  model <- sbjm_fit(
    data, tau = 6, smoothing = "fixed", smoothing_scope = "marker",
    lambda = lambda, maxit = 1L, n_int = 2L, df = 4L
  )
  expect_identical(model$specification$smoothing_scope, "marker")
  expect_identical(model$fit$smoothing_scope, "marker")
  expect_equal(model$fit$lambda_by_marker, lambda, tolerance = 0)
  expect_length(model$fit$lambda, 3L * length(data$markers))
  expect_null(model$fit$lambda_trace)

  reused <- sbjm_fit(
    data, tau = 6, smoothing = "fixed", smoothing_scope = "marker",
    lambda = model$fit$lambda, maxit = 1L, n_int = 2L, df = 4L
  )
  expect_equal(reused$fit$lambda_by_marker, lambda, tolerance = 0)
})

test_that("marker-specific HFS updates every outcome smoothing group", {
  data <- prepare_fixture(36L)
  model <- sbjm_fit(
    data, tau = 6, smoothing = "hfs", smoothing_scope = "marker",
    maxit = 30L, tol = 0.05, hfs_maxit = 2L, n_int = 2L, df = 4L
  )
  groups <- splineBJM:::.sbjm_smoothing_groups(data$markers, "marker")
  expect_length(model$fit$lambda, length(groups))
  expect_true(all(is.finite(model$fit$lambda) & model$fit$lambda > 0))
  expect_setequal(unique(model$fit$lambda_trace$group), groups)
  expect_identical(dim(model$fit$lambda_by_marker), c(2L, 3L))
})

test_that("marker smoothing validates lambda labels and dimensions", {
  data <- prepare_fixture(24L)
  unnamed <- matrix(1, nrow = 2L, ncol = 3L)
  expect_error(
    sbjm_fit(
      data, tau = 6, smoothing = "fixed", smoothing_scope = "marker",
      lambda = unnamed, maxit = 1L, n_int = 2L, df = 4L
    ),
    "marker-by-3 matrix"
  )
  expect_error(
    sbjm_fit(
      data, tau = 6, smoothing = "hfs", smoothing_scope = "marker",
      lambda = c(intercept = 1, time = 0, baseline = 1),
      maxit = 1L, n_int = 2L, df = 4L
    ),
    "positive for HFS"
  )
})

test_that("HFS accounting follows committed cycles", {
  model <- sbjm_fit(
    prepare_fixture(36L), tau = 6, smoothing = "hfs", maxit = 30L,
    tol = 0.05, hfs_maxit = 3L, n_int = 2L, df = 4L
  )
  expect_gt(length(model$fit$loglik_path), 1L)
  expect_identical(model$fit$attempted_iterations, model$fit$iterations)
  expect_identical(
    model$fit$lambda_converged,
    identical(model$fit$hfs_stop_reason, "stationary")
  )
})

test_that("tau must identify a nondegenerate finite regime", {
  data <- prepare_fixture(24L)
  expect_error(sbjm_fit(data, tau = 0), "finite positive")
  expect_error(sbjm_fit(data, tau = 0.1), "two distinct finite support")
  expect_error(sbjm_fit(data, tau = 6, df = 3), "df must")
  expect_error(sbjm_fit(data, tau = 6, lambda = c(1, NA, 1)), "lambda")
  expect_s3_class(sbjm_fit(
    data, tau = 6, lambda = c(1, 1, 1), smoothing = "fixed",
    maxit = 1L, n_int = 2L, df = 4L
  ), "spline_bjm")
})

test_that("prediction reapplies the recipe and permits outcome-free data", {
  fixture <- sbjm_fixture(44L)
  data <- sbjm_prepare(
    fixture$long, id = "id", time = "visit", event_time = "fup",
    event = "event", marker = "marker", value = "value",
    markers = c("m1", "m2"), baseline = ~ age_z + sex,
    transform = c(m2 = "log")
  )
  model <- sbjm_fit(
    data, tau = 6, smoothing = "fixed", maxit = 2L, n_int = 2L, df = 4L
  )
  expect_identical(names(model$baseline_labels), data$baseline)
  expect_identical(unname(model$baseline_labels),
                   data$recipe$baseline_labels)
  prediction <- predict(
    model, fixture$long, landmark = c(1, 2), horizon = c(0.5, 1), step = 0.5
  )
  expect_s3_class(prediction, "spline_bjm_prediction")
  expect_true(all(vapply(prediction$panels, function(panel) {
    all(is.finite(panel$risk)) && all(panel$risk >= 0 & panel$risk <= 1) &&
      all(panel$risk[, 1L] <= panel$risk[, 2L] + 1e-12)
  }, logical(1))))
  path <- tempfile()
  saveRDS(prediction, path)
  expect_equal(as.data.frame(readRDS(path)), as.data.frame(prediction),
               tolerance = 0)

  prospective <- fixture$long[, setdiff(names(fixture$long), c("fup", "event"))]
  future <- predict(model, prospective, landmark = 1, horizon = 1, step = 0.5)
  expect_false(future$outcome_observed)
  expect_error(sbjm_evaluate(future), "no observed outcomes")
})
