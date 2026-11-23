fluctuation_fixture <- function(n = 48L, seed = 44L) {
  set.seed(seed)
  visit <- 0:3
  x <- as.numeric(scale(stats::rnorm(n)))
  follow_up <- stats::runif(n, 4.2, 8)
  event <- stats::rbinom(n, 1, .7)
  G <- matrix(c(.6^2, .015, .015, .15^2), 2L)
  random_effect <- matrix(stats::rnorm(2L * n), n, 2L) %*% chol(G)
  long <- do.call(rbind, lapply(seq_len(n), function(i) {
    data.frame(
      id = i, time = visit, follow_up = follow_up[i], event = event[i],
      marker = "m1",
      value = 1 + .3 * x[i] + .2 * visit + random_effect[i, 1L] +
        random_effect[i, 2L] * visit + stats::rnorm(length(visit), 0, .4),
      x = x[i]
    )
  }))
  sbjm_prepare(
    long, id = "id", time = "time", event_time = "follow_up",
    event = "event", marker = "marker", value = "value", markers = "m1",
    baseline = ~ x
  )
}

test_that("constant-LMM covariance scores match finite differences", {
  skip_if_not_installed("numDeriv")
  data <- fluctuation_fixture()
  prepared <- splineBJM:::.sbjm_constancy_subjects(data, "full", "RIS")
  fit <- splineBJM:::.sbjm_constancy_fit(prepared$subjects, "RIS")
  numeric_gradient <- numDeriv::grad(
    function(par) splineBJM:::.sbjm_constancy_evaluate(
      par, prepared$subjects, "RIS", fit$beta
    )$nll,
    fit$par
  )
  expect_true(fit$qualified)
  expect_equal(fit$gradient, numeric_gradient, tolerance = 1e-5)
  R <- chol(fit$information)
  whitener <- forwardsolve(t(R), diag(nrow(R)))
  expect_equal(
    whitener %*% fit$information %*% t(whitener), diag(nrow(R)),
    tolerance = 1e-10
  )
})

test_that("Woodbury subject scores and information match dense algebra", {
  data <- fluctuation_fixture(32L)
  subjects <- splineBJM:::.sbjm_constancy_subjects(
    data, "full", "RIS"
  )$subjects
  fit <- splineBJM:::.sbjm_constancy_fit(subjects, "RIS")
  covariance <- fit$covariance
  k <- length(fit$beta); p <- length(fit$par)
  score <- matrix(0, length(subjects), k + p)
  information <- matrix(0, k + p, k + p)
  subject_information <- vector("list", length(subjects))
  for (i in seq_along(subjects)) {
    x <- subjects[[i]]
    V <- x$Z %*% covariance$G %*% t(x$Z) +
      diag(covariance$residual, length(x$y))
    Q <- solve(V); residual <- x$y - drop(x$X %*% fit$beta)
    Qr <- drop(Q %*% residual)
    dV <- c(
      lapply(covariance$dG, function(D) x$Z %*% D %*% t(x$Z)),
      list(diag(covariance$dresidual, length(x$y)))
    )
    score[i, seq_len(k)] <- drop(crossprod(x$X, Qr))
    score[i, k + seq_len(p)] <- vapply(dV, function(D) {
      .5 * (sum(Qr * (D %*% Qr)) - sum(Q * D))
    }, numeric(1L))
    information_i <- matrix(0, k + p, k + p)
    information_i[seq_len(k), seq_len(k)] <- crossprod(x$X, Q %*% x$X)
    for (a in seq_len(p)) for (b in a:p) {
      value <- .5 * sum((Q %*% dV[[a]]) * t(Q %*% dV[[b]]))
      information_i[k + a, k + b] <- value
      information_i[k + b, k + a] <- value
    }
    information <- information + information_i
    subject_information[[i]] <- information_i
  }
  expect_equal(unname(fit$scores), score, tolerance = 1e-8)
  expect_equal(unname(fit$information), information, tolerance = 1e-8)
  expect_equal(
    lapply(fit$subject_information, unname), subject_information,
    tolerance = 1e-8
  )
})

test_that("full-grid ties use one grouped post-jump value", {
  data <- fluctuation_fixture(72L, 205L)
  data$data$evt <- 1L
  data$data$fup_time <- round(data$data$fup_time)
  prepared <- splineBJM:::.sbjm_constancy_subjects(data, "event", "RI")
  fit <- splineBJM:::.sbjm_constancy_fit(prepared$subjects, "RI")
  order <- splineBJM:::.sbjm_constancy_order(
    prepared$subject, data$baseline, "event"
  )
  event_grid <- sort(unique(prepared$subject$fup_time))
  tie_count <- tabulate(match(prepared$subject$fup_time, event_grid),
                        length(event_grid))
  expect_equal(order$grid, event_grid)
  expect_equal(order$tie_size, tie_count)
  expect_equal(order$increment, tie_count / nrow(prepared$subject),
               tolerance = 1e-12)
  expect_equal(unname(order$q),
               1 * outer(prepared$subject$fup_time, event_grid, `<=`))

  statistic <- splineBJM:::.sbjm_constancy_statistic(fit, order)
  cumulative <- t(order$q) %*% fit$scores
  whitened <- t(forwardsolve(t(chol(fit$information)), t(cumulative)))
  manual_path <- rowSums(whitened^2)
  expect_equal(statistic$process$score, manual_path, tolerance = 1e-12)
  expect_equal(statistic$statistic,
               sum(order$increment * manual_path), tolerance = 1e-12)
})

test_that("grouping does not manufacture an ordering within a complete tie", {
  fit <- list(
    scores = rbind(c(1, 0), c(-1, 0)),
    information = diag(2), beta = 0, par = 0
  )
  order <- list(
    q = matrix(1, 2, 1), grid = 4, F = 1, increment = 1,
    tie_rank = NA_integer_, tie_size = 2L, tail_probability = 0,
    survival = NULL, warnings = character()
  )
  grouped <- splineBJM:::.sbjm_constancy_statistic(fit, order)
  pseudo_cumulative <- rbind(fit$scores[1L, ], colSums(fit$scores))
  pseudo_path <- rowSums(pseudo_cumulative^2) / 2
  pseudo_statistic <- sum(c(.5, .5) * pseudo_path)
  expect_equal(grouped$statistic, 0, tolerance = 0)
  expect_gt(pseudo_statistic, 0)
})

test_that("grouped full-grid statistic is invariant to subject relabeling", {
  data <- fluctuation_fixture(72L, 206L)
  data$data$evt <- 1L
  data$data$fup_time <- round(data$data$fup_time)
  relabeled <- data
  ids <- unique(as.character(data$data$subject_id))
  label <- setNames(sprintf("new_%03d", rev(seq_along(ids))), ids)
  relabeled$data$subject_id <- unname(label[
    as.character(relabeled$data$subject_id)
  ])
  relabeled$data <- relabeled$data[
    order(relabeled$data$subject_id, relabeled$data$time),
  ]

  evaluate <- function(x) {
    prepared <- splineBJM:::.sbjm_constancy_subjects(x, "event", "RI")
    fit <- splineBJM:::.sbjm_constancy_fit(prepared$subjects, "RI")
    order <- splineBJM:::.sbjm_constancy_order(
      prepared$subject, x$baseline, "event"
    )
    splineBJM:::.sbjm_constancy_statistic(fit, order)$statistic
  }
  expect_equal(evaluate(data), evaluate(relabeled), tolerance = 1e-8)
})

test_that("raw fitted-score statistic is affine invariant", {
  data <- fluctuation_fixture(52L, 207L)
  data$data$evt <- 1L
  prepared <- splineBJM:::.sbjm_constancy_subjects(data, "event", "RI")
  order <- splineBJM:::.sbjm_constancy_order(
    prepared$subject, data$baseline, "event"
  )
  fit <- splineBJM:::.sbjm_constancy_fit(prepared$subjects, "RI")
  transformed <- lapply(prepared$subjects, function(subject) {
    subject$y <- 2.3 + 1.7 * subject$y
    subject
  })
  transformed_fit <- splineBJM:::.sbjm_constancy_fit(
    transformed, "RI"
  )
  original_statistic <- splineBJM:::.sbjm_constancy_statistic(fit, order)
  transformed_statistic <- splineBJM:::.sbjm_constancy_statistic(
    transformed_fit, order
  )
  expect_true(fit$qualified)
  expect_true(transformed_fit$qualified)
  expect_equal(
    transformed_statistic$statistic, original_statistic$statistic,
    tolerance = 1e-6
  )
})

test_that("the terminal atom retains only the fitted score residual", {
  data <- fluctuation_fixture(72L, 208L)
  prepared <- splineBJM:::.sbjm_constancy_subjects(data, "full", "RI")
  fit <- splineBJM:::.sbjm_constancy_fit(prepared$subjects, "RI")
  order <- splineBJM:::.sbjm_constancy_order(
    prepared$subject, data$baseline, "full"
  )
  expect_true(is.infinite(tail(order$grid, 1L)))
  expect_equal(unname(order$q[, ncol(order$q)]), rep(1, nrow(order$q)))
  statistic <- splineBJM:::.sbjm_constancy_statistic(fit, order)
  expect_equal(
    tail(statistic$process$score, 1L), fit$standardized_score^2,
    tolerance = 1e-12
  )
  expect_lt(tail(statistic$process$score, 1L), 1e-8)
  expect_equal(sum(statistic$process$integration_weight), 1,
               tolerance = 1e-12)
})

test_that("null simulation is deterministic and restandardized", {
  data <- fluctuation_fixture(36L, 333L)
  prepared <- splineBJM:::.sbjm_constancy_subjects(data, "full", "RI")
  fit <- splineBJM:::.sbjm_constancy_fit(prepared$subjects, "RI")
  set.seed(818L)
  old_seed <- .Random.seed
  streams <- splineBJM:::.sbjm_constancy_rng_streams(11L, 2L)
  expect_identical(.Random.seed, old_seed)
  first <- splineBJM:::.sbjm_constancy_simulate_null(
    prepared$subjects, fit, "RI", streams[[1L]], TRUE
  )
  second <- splineBJM:::.sbjm_constancy_simulate_null(
    prepared$subjects, fit, "RI", streams[[1L]], TRUE
  )
  expect_equal(first, second, tolerance = 0)
  expect_identical(.Random.seed, old_seed)
  values <- unlist(lapply(first, `[[`, "y"), use.names = FALSE)
  expect_equal(mean(values), 0, tolerance = 1e-14)
  expect_equal(stats::sd(values), 1, tolerance = 1e-14)
})

test_that("CE CvM uses a reproducible full-refit parametric bootstrap", {
  data <- fluctuation_fixture(48L, 919L)
  first <- sbjm_test_marker(
    data, B = 3L, seed = 9L, random = "RI"
  )
  second <- sbjm_test_marker(
    data, B = 3L, seed = 9L, random = "RI"
  )
  expect_s3_class(first, "sbjm_marker_test")
  expect_equal(first$bootstrap_draws, second$bootstrap_draws, tolerance = 0)
  expect_true(first$test$evaluable)
  expect_equal(nrow(first$bootstrap_draws), 3L)
  expect_equal(first$test$grid, "full")
  expect_true(first$settings$conditional_on_realized_visit_survival_design)
  expect_false(first$settings$event_order_probabilities_refitted)
  expect_true(first$settings$longitudinal_null_refitted)
  exceedances <- sum(
    first$bootstrap_draws$statistic >= first$test$statistic - 1e-12
  )
  expect_equal(first$test$p_value, (1 + exceedances) / 4)
  expect_equal(first$effect$integrated_score_drift_squared,
               first$effect$statistic / first$test$subjects)
  expect_equal(first$test$statistic,
               first$test$mean_statistic + first$test$covariance_statistic,
               tolerance = 1e-10)
})

test_that("parallel bootstrap preserves serial results for CE and CCA", {
  data <- fluctuation_fixture(48L, 919L)
  for (analysis in c("full", "event")) {
    set.seed(818L)
    before <- .Random.seed
    serial <- sbjm_test_marker(data, B = 5L, seed = 9L, random = "RI",
                               analysis = analysis)
    parallel <- sbjm_test_marker(data, B = 5L, seed = 9L, random = "RI",
                                 analysis = analysis, workers = 2L)
    expect_identical(.Random.seed, before)
    expect_equal(parallel$bootstrap_attempts, serial$bootstrap_attempts,
                 tolerance = 0)
    expect_equal(parallel$bootstrap, serial$bootstrap, tolerance = 0)
    expect_true(parallel$test$evaluable)
    expect_equal(parallel$settings$workers, 2L)
    if (analysis == "event") {
      expected_n <- length(unique(data$data$subject_id[data$data$evt == 1L]))
      expect_equal(parallel$test$subjects, expected_n)
      expect_equal(parallel$test$censored, 0L)
      expect_equal(parallel$event_time$tail_probability, 0)
      expect_equal(parallel$test$analysis, "complete-case score process")
    }
  }
})

test_that("socket bootstrap workers use the loaded package and preserve draws", {
  skip_on_cran()
  data <- fluctuation_fixture(36L, 44L)
  serial <- sbjm_test_marker(data, B = 2L, seed = 9L, random = "RI",
    workers = 1L)
  testthat::local_mocked_bindings(
    makeCluster = function(spec, type, ...) parallel::makePSOCKcluster(spec, ...),
    .package = "parallel"
  )
  socket <- sbjm_test_marker(data, B = 2L, seed = 9L, random = "RI",
    workers = 2L)
  expect_identical(socket$bootstrap_attempts, serial$bootstrap_attempts)
  expect_identical(socket$bootstrap, serial$bootstrap)
  expect_false(exists(".sbjm_constancy_bootstrap_context", envir = .GlobalEnv,
    inherits = FALSE))
})

test_that("parallel failures retain attempt order and the same failure cap", {
  skip_on_os("windows") # Mocked namespace bindings are inherited by fork workers.
  streams <- splineBJM:::.sbjm_constancy_rng_streams(9L, 5L)
  local_mocked_bindings(
    .sbjm_constancy_simulate_null = function(subjects, fit, random, state,
                                           restandardize) {
      which(vapply(streams, identical, logical(1L), state))
    },
    .sbjm_constancy_lme4_context = function(...) list(provenance = list()),
    .sbjm_constancy_lme4_refit = function(subjects, random, context, score_tol) {
      if (subjects %in% c(2L, 4L)) return(list(fit = NULL, error = "failed fit"))
      list(fit = list(index = subjects, standardized_score = 0,
                     information_rcond = 1), retried = FALSE)
    },
    .sbjm_constancy_statistic = function(fit, order) {
      list(statistic = fit$index, mean = fit$index, covariance = 0)
    }, .package = "splineBJM"
  )
  run <- function(workers, B) splineBJM:::.sbjm_constancy_parametric_bootstrap(
    list(), list(par = 0), list(), list(statistic = 1, mean = 1, covariance = 0),
    B, 9L, "RI", TRUE, 5L, workers
  )
  serial <- run(1L, 3L)
  parallel <- run(3L, 3L)
  expect_equal(parallel$attempts, serial$attempts, tolerance = 0)
  expect_equal(parallel$draws$attempt, c(1L, 3L, 5L))
  expect_true(parallel$all_valid)
  serial_failed <- run(1L, 4L)
  parallel_failed <- run(3L, 4L)
  expect_equal(parallel_failed$attempts, serial_failed$attempts, tolerance = 0)
  expect_equal(nrow(parallel_failed$attempts), 4L)
  expect_false(parallel_failed$all_valid)
  expect_true(all(is.na(parallel_failed$summary$p_value)))
})

test_that("score tolerance changes qualification without changing lme4 estimates", {
  data <- fluctuation_fixture()
  subjects <- splineBJM:::.sbjm_constancy_subjects(data, "full", "RIS")$subjects
  fit <- splineBJM:::.sbjm_constancy_fit(subjects, "RIS",
    score_tol = 1)
  expect_gt(fit$standardized_score, 0)
  strict <- splineBJM:::.sbjm_constancy_fit(subjects, "RIS",
    score_tol = fit$standardized_score / 2)
  loose <- splineBJM:::.sbjm_constancy_fit(subjects, "RIS",
    score_tol = fit$standardized_score * 2)
  expect_false(strict$qualified)
  expect_true(loose$qualified)
  expect_identical(strict$par, loose$par)
  expect_identical(strict$scores, loose$scores)
  expect_identical(strict$information, loose$information)
  expect_identical(loose$optimizer_refinement_iterations, 0L)
})

test_that("lme4-only RI and RIS bootstraps preserve worker-invariant results", {
  skip_if_not_installed("lme4")
  data <- fluctuation_fixture()
  for (random in c("RI", "RIS")) {
    original <- sbjm_test_marker(data, B = 3L, seed = 9L, random = random)
    fast <- sbjm_test_marker(data, B = 3L, seed = 9L, random = random)
    parallel <- sbjm_test_marker(data, B = 3L, seed = 9L, random = random,
      workers = 2L)
    expect_identical(fast$null, original$null)
    expect_identical(fast$process, original$process)
    expect_identical(fast$bootstrap_attempts$rng_state, original$bootstrap_attempts$rng_state)
    expect_identical(fast$bootstrap, parallel$bootstrap)
    expect_identical(fast$bootstrap_attempts, parallel$bootstrap_attempts)
    expect_true(fast$test$evaluable)
    expect_true(all(fast$bootstrap_attempts$score_root[fast$bootstrap_attempts$valid] < 1e-4))
    expect_identical(fast$settings$refinement, FALSE)
  }
})

test_that("lme4 templates are initialized inside socket workers", {
  skip_on_cran()
  skip_if_not_installed("lme4")
  data <- fluctuation_fixture()
  serial <- sbjm_test_marker(data, B = 2L, seed = 9L, random = "RIS")
  testthat::local_mocked_bindings(
    makeCluster = function(spec, type, ...) parallel::makePSOCKcluster(spec, ...),
    .package = "parallel")
  socket <- sbjm_test_marker(data, B = 2L, seed = 9L, random = "RIS",
    workers = 2L)
  expect_identical(serial$bootstrap_attempts, socket$bootstrap_attempts)
  expect_identical(serial$bootstrap, socket$bootstrap)
  expect_false(exists(".sbjm_constancy_bootstrap_context", envir = .GlobalEnv,
    inherits = FALSE))
})

test_that("a package refit does not mutate its reusable template", {
  skip_if_not_installed("lme4")
  data <- fluctuation_fixture()
  subjects <- splineBJM:::.sbjm_constancy_subjects(data, "full", "RIS")$subjects
  control <- lme4::lmerControl(optimizer = "bobyqa",
    optCtrl = list(rhoend = 1e-10, maxfun = 100000L))
  context <- splineBJM:::.sbjm_constancy_lme4_context(subjects, "RIS", control)
  theta <- lme4::getME(context$template, "theta")
  response <- context$template@frame$y
  fit <- splineBJM:::.sbjm_constancy_fit(subjects, "RIS")
  simulated <- splineBJM:::.sbjm_constancy_simulate_null(subjects, fit, "RIS",
    splineBJM:::.sbjm_constancy_rng_streams(9L, 1L)[[1L]], TRUE)
  splineBJM:::.sbjm_constancy_lme4_refit(simulated, "RIS", context, 1e-4)
  expect_identical(lme4::getME(context$template, "theta"), theta)
  expect_identical(context$template@frame$y, response)
})

test_that("package warnings survive same-data retries and failed draws", {
  seen <- list()
  local_mocked_bindings(.sbjm_constancy_lme4_fit = function(subjects, random,
      context, retry, score_tol) {
    seen[[length(seen) + 1L]] <<- subjects
    if (!retry) {
      error <- simpleError("template failure")
      attr(error, "package_diagnostics") <- "package warning before failure"
      stop(error)
    }
    list(qualified = TRUE, package_diagnostics = "fresh package warning")
  }, .package = "splineBJM")
  subjects <- list(y = 1:4)
  result <- splineBJM:::.sbjm_constancy_lme4_refit(subjects, "RI",
    list(), 1e-4)
  expect_true(result$retried)
  expect_identical(seen, list(subjects, subjects))
  expect_match(result$package_diagnostics, "package warning before failure")
  expect_match(result$package_diagnostics, "fresh package warning")
})

test_that("failed package attempts keep their diagnostics in the public ledger", {
  local_mocked_bindings(
    .sbjm_constancy_lme4_context = function(...) list(provenance = list()),
    .sbjm_constancy_simulate_null = function(...) list(),
    .sbjm_constancy_lme4_refit = function(...) list(fit = NULL,
      retried = TRUE, error = "same-data retry failed", package_diagnostics = "retained package warning"),
    .package = "splineBJM")
  result <- splineBJM:::.sbjm_constancy_parametric_bootstrap(list(), list(par = 0),
    list(), list(statistic = 1, mean = 1, covariance = 1), B = 2L, seed = 9L,
    random = "RI", restandardize = TRUE,
    max_attempts = 3L)
  expect_identical(result$fit_diagnostics$attempt, 1:2)
  expect_true(all(result$attempts$retried))
  expect_true(all(result$fit_diagnostics$package_diagnostics == "retained package warning"))
  expect_true(all(is.na(result$summary$p_value)))
})

test_that("package fits retain package diagnostics", {
  skip_if_not_installed("lme4")
  data <- fluctuation_fixture()
  subjects <- splineBJM:::.sbjm_constancy_subjects(data, "full", "RI")$subjects
  context <- splineBJM:::.sbjm_constancy_lme4_context(subjects, "RI", lme4::lmerControl())
  original_refit <- lme4::refit
  local_mocked_bindings(refit = function(...) {
    warning("record this package warning")
    original_refit(...)
  }, .package = "lme4")
  result <- splineBJM:::.sbjm_constancy_lme4_refit(subjects, "RI",
    context, 1e-4)
  expect_true(result$fit$qualified)
  expect_match(result$package_diagnostics, "record this package warning")
  expect_lt(result$fit$standardized_score, 1e-4)
})

test_that("observed score evaluation agrees with lme4 ML without optimization", {
  data <- fluctuation_fixture()
  for (random in c("RI", "RIS")) {
    subjects <- splineBJM:::.sbjm_constancy_subjects(data, "full", random)$subjects
    context <- splineBJM:::.sbjm_constancy_lme4_context(subjects, random,
      splineBJM:::.sbjm_constancy_lme4_control())
    fit <- splineBJM:::.sbjm_constancy_lme4_extract(context$template,
      subjects, random, character(), 1e-4)
    expect_equal(unname(fit$beta), unname(lme4::fixef(context$template)), tolerance = 1e-9)
    expect_equal(as.numeric(fit$covariance$G), as.numeric(lme4::VarCorr(context$template)$id),
      tolerance = 1e-12)
    expect_equal(fit$covariance$residual, stats::sigma(context$template)^2, tolerance = 1e-12)
    expect_equal(fit$loglik, as.numeric(stats::logLik(context$template)), tolerance = 1e-10)
    expect_identical(fit$optimizer_refinement, "none")
  }
  expect_false(any(c("maxit", "trim", "bootstrap_engine", "bootstrap_refine") %in%
    names(formals(sbjm_test_marker))))
  expect_equal(eval(formals(sbjm_test_marker)$analysis)[1L], "full")
})

test_that("obsolete calls and lme4 design reductions fail explicitly", {
  data <- fluctuation_fixture()
  expect_error(sbjm_test_marker(data, 3L, 9L, "RI", 500L), "Use named screening")
  expect_error(sbjm_test_marker(data, bootstrap_engine = "internal"), "were removed")
  subjects <- splineBJM:::.sbjm_constancy_subjects(data, "full", "RI")$subjects
  subjects <- lapply(subjects, function(x) { x$X <- cbind(x$X, x$X[, 1]); x })
  context <- splineBJM:::.sbjm_constancy_lme4_context(subjects, "RI",
    splineBJM:::.sbjm_constancy_lme4_control())
  expect_error(splineBJM:::.sbjm_constancy_lme4_extract(context$template,
    subjects, "RI", character(), 1e-4), "changed the fixed-effect columns")
})


test_that("incomplete bootstrap printing reports actual accepted draws", {
  data <- fluctuation_fixture()
  x <- sbjm_test_marker(data, B = 2L, random = "RI", seed = 9L)
  x$bootstrap_draws <- x$bootstrap_draws[1L, , drop = FALSE]
  x$test$evaluable <- FALSE
  x$test$p_value <- NA_real_
  output <- capture.output(print(x))
  expect_true(any(grepl("1 / 2 accepted draws", output, fixed = TRUE)))
  expect_true(any(grepl("Unevaluable", output, fixed = TRUE)))
})

test_that("raw and multi-marker inputs preserve prepared CE and CCA results", {
  fixture <- fluctuation_fixture(48L, 919L)
  raw <- as.data.frame(fixture$data)
  raw <- data.frame(patient = raw$subject_id, visit = raw$time,
    followup = raw$fup_time, status = raw$evt, x = raw[[fixture$baseline]],
    m1 = exp(raw$y), m2 = raw$y + raw$time^2)
  mapping <- list(id = "patient", time = "visit", event_time = "followup",
    event = "status", baseline = ~ x, transform = c(m1 = "log"))
  single <- do.call(sbjm_prepare, c(list(data = raw, format = "wide",
    markers = "m1"), mapping))
  multi <- do.call(sbjm_prepare, c(list(data = raw, format = "wide",
    markers = c("m1", "m2")), mapping))
  before <- serialize(multi, NULL)
  long <- rbind(
    transform(raw, biomarker = "m1", measurement = m1),
    transform(raw, biomarker = "m2", measurement = m2))
  for (analysis in c("full", "event")) {
    settings <- list(B = 3L, seed = 9L, random = "RI", analysis = analysis)
    reference <- do.call(sbjm_test_marker, c(list(data = single), settings))
    candidates <- list(
      do.call(sbjm_test_marker, c(list(data = raw, target = "m1"), mapping, settings)),
      do.call(sbjm_test_marker, c(list(data = long, target = "m1",
        format = "long", marker = "biomarker", value = "measurement"), mapping, settings)),
      do.call(sbjm_test_marker, c(list(data = multi, target = "m1"), settings)))
    for (result in candidates) {
      expect_identical(result$marker, reference$marker)
      expect_identical(result$null, reference$null)
      expect_identical(result$process, reference$process)
      expect_identical(result$bootstrap_draws, reference$bootstrap_draws)
      expect_identical(result$bootstrap_attempts, reference$bootstrap_attempts)
      expect_identical(result$bootstrap, reference$bootstrap)
      expect_identical(result$effect, reference$effect)
    }
  }
  expect_identical(serialize(multi, NULL), before)
})

test_that("target selection rejects ambiguous inputs and preprocessing overrides", {
  single <- fluctuation_fixture()
  expect_error(sbjm_test_marker(as.data.frame(single$data)), "target must name one")
  expect_error(sbjm_test_marker(single, target = c("m1", "m2")), "target must name one")
  expect_error(sbjm_test_marker(single, target = "unknown"), "not present")
  expect_error(sbjm_test_marker(single, event = "status"), "already contain")
  expect_error(sbjm_test_marker(single, transform = c(m1 = "log")), "already contain")
  multi <- single
  extra <- as.data.frame(single$data)
  extra$oc <- "m2"
  extra$subject_id <- paste0("other_", extra$subject_id)
  multi$data <- data.table::as.data.table(rbind(as.data.frame(single$data), extra))
  multi$markers <- c("m1", "m2")
  expect_error(sbjm_test_marker(multi), "target must name one")
  expect_error(sbjm_test_marker(multi, target = "m1"), "no usable target observations")
})
