test_that('no-LTS mode rejects incompatible options rather than dropping them', {
  d <- no_lts_fixture()
  expect_error(sbjm_fit(d, lts = FALSE), 'explicit survival_model')
  expect_error(sbjm_fit(d, lts = NA), 'TRUE or FALSE')
  expect_error(sbjm_fit(d, lts = FALSE, tau = 12), 'tau = NULL')
  expect_error(sbjm_fit(d, lts = FALSE, tau = Inf), 'tau = NULL')
  expect_error(sbjm_fit(d, lts = FALSE, survival_model = 'weibull', n_int = 8), 'quad_order')
  expect_error(fit_no_lts(d, sharing = 'separate'), 'requires an LTS')
  expect_error(fit_no_lts(d, mean_extrapolation = 'clamp'), 'linear')
  expect_error(sbjm_fit(d, tau = 12, quad_order = 64), 'for no-LTS')
  expect_error(fit_no_lts(d, basis_boundary = c(-1, 5)), 'nonnegative')
})

test_that('Weibull is estimated from unique observed subject records', {
  d <- no_lts_fixture(80L)
  s <- ns('sbjm_subject_table')(d$data, unique(d$data$subject_id), d$baseline)
  w <- ns('.sbjm_fit_weibull')(s, d$baseline)
  eta <- ns('.sbjm_weibull_eta')(w, s)
  expect_equal(w$n_subject, 80L)
  expect_equal(eta, unname(drop(w$model$x %*% w$aft)), tolerance = 1e-12)
  expect_equal(unname(exp(w$log_lambda + drop(w$model$x[, -1, drop = FALSE] %*% w$ph))),
    exp(-w$shape * eta), tolerance = 1e-12)
  for (i in c(1, 3, 20)) {
    t <- c(0, 1, 10, 20)
    expect_equal(exp(-ns('.sbjm_weibull_hazard')(t, eta[i], w$shape)),
      pweibull(t, w$shape, exp(eta[i]), lower.tail = FALSE), tolerance = 1e-12)
    z <- ns('.sbjm_weibull_interval')(eta[i], w$shape, 2, order = 64L)
    expect_equal(pweibull(z$u, w$shape, exp(eta[i]), lower.tail = FALSE),
      pweibull(2, w$shape, exp(eta[i]), lower.tail = FALSE) * (1 - ns('.sbjm_legendre')(64L)$q)^4,
      tolerance = 1e-12)
  }
  noevent <- s; noevent$evt <- 0L
  expect_error(ns('.sbjm_fit_weibull')(noevent, d$baseline), 'without observed events')
  duplicate <- rbind(s, s[1, ])
  expect_error(ns('.sbjm_fit_weibull')(duplicate, d$baseline), 'one positive')
  s[[d$baseline[1]]] <- 1
  expect_error(ns('.sbjm_fit_weibull')(s, d$baseline), 'rank deficient')
})

test_that('full-support probability quadrature preserves mass including tiny survival', {
  for (c in c(0, 2, 20, 1600)) {
    z <- ns('.sbjm_weibull_interval')(0, 1, c, order = 64L)
    expect_true(all(z$u > c & is.finite(z$u) & z$p > 0))
    expect_equal(sum(z$p), 1, tolerance = 1e-12)
    expect_equal(z$log_mass, -c, tolerance = 1e-12)
    expect_equal(ns('.sbjm_logsumexp')(z$log_p), -c, tolerance = 1e-12)
    # E[exp(-2 (T-c)) | T>c] = 1/3 for exponential rate 1.
    expect_equal(sum(z$p * exp(-2 * (z$u - c))), 1/3, tolerance = 1e-10)
  }
  z <- ns('.sbjm_weibull_interval')(0, 1, 2, 5, 64L)
  expect_equal(exp(z$log_mass), exp(-2) - exp(-5), tolerance = 1e-12)
  expect_true(all(z$u > 2 & z$u < 5))
  expect_error(ns('.sbjm_weibull_interval')(-1000, 2, 10), 'overflow')
})

test_that('linear extension preserves constants and affine curves and boundary derivatives', {
  f <- ns('sbjm_basis_maker')(c(0, 10), 4L, extension = 'linear')
  u <- c(-2, 0, 1, 5, 10, 15, 30)
  expect_equal(drop(f(u) %*% rep(1, 4)), rep(1, length(u)), tolerance = 1e-12)
  expect_equal(drop(f(u) %*% c(-10, 0, 10, 20)), u, tolerance = 1e-10)
  for (b in c(0, 10)) {
    h <- 1e-5
    left <- (f(b) - f(b - h)) / h
    right <- (f(b + h) - f(b)) / h
    expect_lt(max(abs(left - right)), 2e-7)
  }
})

test_that('single-regime fits remove every free LTS coefficient', {
  d <- no_lts_fixture()
  m <- fit_no_lts(d)
  expect_identical(m$fit$nE, 0L)
  expect_length(m$fit$theta, m$fit$nD)
  expect_equal(m$fit$nD, (2 + length(d$baseline)) * length(d$markers) * m$fit$df)
  expect_null(m$fit$omega_lts); expect_null(m$fit$residual_lts)
  expect_null(m$fit$Omega_lts); expect_null(m$fit$sb_lts)
  expect_null(m$fit$tau); expect_true(all(m$support$tail == 0))
  expect_equal(m$fit$basis_boundary, c(0, max(m$subject$fup_time)))
  expect_equal(m$fit$loglik_joint,
    m$fit$loglik_conditional_longitudinal + m$fit$loglik_survival, tolerance = 1e-10)
  expect_equal(m$fit$loglik_survival, as.numeric(logLik(m$survival$model)), tolerance = 1e-10)
  q2 <- ns('.sbjm_support_no_lts')(m$subject, m$survival, 16L)
  event <- which(m$subject$evt == 1L)
  expect_equal(vapply(q2$nodes[event], function(z) z$u, numeric(1)), m$subject$fup_time[event])
  m$fit$converged <- TRUE; m$fit$lambda_converged <- TRUE
  m$fit$quadrature_ok <- FALSE
  expect_false(ns('.sbjm_fit_qualified')(m$fit))
  expect_error(predict(m, landmark = 0, horizon = 1, step = .5), 'quad_order')
})

test_that('no-LTS C++ and reference batch calculations agree for correlated RI/RIS', {
  for (K in c(1L, 5L)) for (block in c(1L, 2L)) {
    set.seed(260916 + K + block)
    p <- 1L; df <- 4L; M <- 3L * K; q <- K * block
    sdat <- lapply(c(3L, 4L), function(visits) list(y = rnorm(visits * K),
      t = rep(seq(0, 1, length.out = visits), each = K),
      mk = rep(seq_len(K), visits), x = .3))
    # Irregular marker schedules retain one or more observations for every subject.
    if (K == 5L) for (i in seq_along(sdat)) {
      keep <- seq_along(sdat[[i]]$y) %% 3L != 0L
      for (key in c('y', 't', 'mk')) sdat[[i]][[key]] <- sdat[[i]][[key]][keep]
    }
    basis <- ns('sbjm_basis_maker')(c(0, 5), df, extension = 'linear')
    support <- list(nodes = list(data.frame(u = 14, p = 1),
      data.frame(u = c(1, 3, 8, 20), p = c(.1, .2, .4, .3))), tail = c(0, 0))
    cfg <- list(K = K, q = q, nD = df * M, nE = 0L,
      A = lapply(sdat, ns('sbjm_X_tail'), K = K, p = p),
      Bf = lapply(support$nodes, function(x) lapply(x$u, basis)),
      Zlist = lapply(sdat, function(x) {
        Z <- matrix(0, length(x$y), q)
        Z[cbind(seq_along(x$y), block * (x$mk - 1L) + 1L)] <- 1
        if (block == 2L) Z[cbind(seq_along(x$y), block * x$mk)] <- x$t
        Z
      }), omega_sharing = 'SHARED', residual_sharing = 'SHARED', residual_family = 'MARKER_DIAG')
    state <- list(theta = rnorm(df * M, sd = .1), omega = list(family = 'HCS', sd = rep(.8, q), rho = .1),
      residual = list(family = 'MARKER_DIAG', variance = rep(.7, K)))
    cp <- ns('.sbjm_engine')(cfg, sdat, support, 'compiled')$pass
    rp <- ns('.sbjm_engine')(cfg, sdat, support, 'reference')$pass
    for (trend in c(FALSE, TRUE)) {
      state$omega_trend <- if (trend) list(slope = rep(.03, K)) else NULL
      state$residual_trend <- if (trend) list(slope = rep(-.02, K)) else NULL
      for (mean in c(FALSE, TRUE)) for (variance in c(FALSE, TRUE)) {
        actual <- cp(state, mean, variance)
        expect_equal(actual, rp(state, mean, variance), tolerance = 1e-10)
        expect_true(all(actual$wE == 0))
        if (mean) { expect_equal(dim(actual$Aee), c(0L, 0L)); expect_length(actual$be, 0L) }
      }
    }
    bad <- support; bad$tail[1] <- .1
    expect_error(ns('.sbjm_engine')(cfg, sdat, bad), 'cannot contain aggregate tail mass')
    state$residual_trend <- list(slope = rep(1000, K))
    expect_error(cp(state), 'invalid|positive|factor|finite|definite|covariance')
  }
})

test_that('no-LTS prediction recovers survival-only risks with a constant longitudinal density', {
  m <- fit_no_lts(no_lts_fixture(30L))
  m$fit$theta[] <- 0
  m$fit$omega_trend <- NULL; m$fit$residual_trend <- NULL
  pr <- predict(m, landmark = 0, horizon = c(0, 1, 5, 25), quad_order = 16L)
  panel <- pr$panels[[1L]]
  eta <- ns('.sbjm_weibull_eta')(m$survival, panel$subject)
  expected <- t(vapply(eta, function(e) -expm1(-ns('.sbjm_weibull_hazard')(
    c(0, 1, 5, 25), e, m$survival$shape)), numeric(4)))
  expect_equal(unname(panel$risk), expected, tolerance = 1e-12)
  expect_true(all(panel$integration$quadrature_ok))
  expect_true(tail(panel$extrapolated_horizon, 1))
  bm <- sbjm_predict_biomarker(m, landmark = 0, horizon = c(1, 20),
    quad_order = 8L, scale = 'model')
  groups <- ns('.sbjm_biomarker_groups')(bm)
  expect_true(all(vapply(groups, function(x) abs(sum(x$weight) - 1) < 1e-12, logical(1))))
  expect_true(all(bm$components$event_time > bm$components$time))
  expect_true(all(is.finite(bm$components$event_time)))
  latent <- sbjm_predict_biomarker(m, landmark = 0, horizon = 1, quad_order = 8L,
    scale = 'model', target = 'latent')
  measurement <- bm$components[bm$components$horizon == 1, ]
  expect_equal(measurement$sd^2 - latent$components$sd^2,
    rep(m$fit$residual$variance[1], nrow(measurement)), tolerance = 1e-10)
  m$survival$shape <- .8
  m$fit$omega_trend <- list(slope = .02)
  uncertified <- sbjm_predict_biomarker(m, landmark = 0, horizon = 1,
    quad_order = 8L, scale = 'model')
  expect_warning(mu <- summary(uncertified, type = 'mean'), 'not certified')
  expect_true(all(is.na(mu$estimate)))
})

test_that('independent adaptive integration detects a concentrated posterior', {
  basis <- ns('sbjm_basis_maker')(c(0, 10), 4L, extension = 'linear')
  sdat <- list(list(y = 5, t = 0, mk = 1L, x = numeric()))
  model <- list(K = 1L, p = 0L, q = 1L, random = 'RI', nD = 8L, nE = 0L,
    df = 4L, theta = c(-10, 0, 10, 20, rep(0, 4)), Bfun = basis, lts = FALSE,
    omega = list(family = 'IND', sd = .05), residual = list(family = 'COMMON', variance = .25))
  results <- list()
  for (sigma in c(.5, .07)) {
    model$residual$variance <- sigma^2 - .05^2
    # Split at known peak locations: an unseeded adaptive routine can miss it.
    edges <- c(0, 5 - 8 * sigma, 5, 5 + 8 * sigma, Inf)
    reference <- sum(vapply(seq_len(length(edges) - 1L), function(j)
      integrate(function(u) dnorm(5, u, sigma) * dexp(u, .2), edges[j], edges[j + 1L],
        rel.tol = 1e-11, abs.tol = 1e-13, subdivisions = 2000L)$value, numeric(1)))
    exact <- .2 * exp(-.2 * 5 + .2^2 * sigma^2 / 2) * pnorm((5 - .2 * sigma^2) / sigma)
    expect_equal(reference, exact, tolerance = 1e-10)
    ll <- vapply(c(64L, 128L, 256L), function(Q) {
      z <- ns('.sbjm_weibull_interval')(log(5), 1, 0, order = Q, power = 1L)
      support <- list(nodes = list(data.frame(u = z$u, p = z$p)), tail = 0)
      native <- ns('.sbjm_no_lts_pass')(model, sdat, support)$ll
      direct <- ns('.sbjm_logsumexp')(log(z$p) + dnorm(5, z$u, sigma, log = TRUE))
      expect_equal(native, direct, tolerance = 1e-10)
      native
    }, numeric(1))
    if (sigma == .5) expect_lt(abs(expm1(tail(ll, 1) - log(reference))), 1e-8)
    else expect_gt(abs(expm1(ll[1] - ll[2])), 1e-6)
    results[[as.character(sigma)]] <- c(reference = reference, exp(ll))
  }
  expect_true(all(is.finite(unlist(results))))
})

test_that('every advertised covariance family fits without LTS for K1/K5 RI/RIS', {
  for (K in c(1L, 5L)) {
    d <- no_lts_fixture(35L, K = K)
    for (random in c('RI', 'RIS')) for (family in c('HCS', 'IND', 'UN', 'RR_DIAG')) {
      m <- fit_no_lts(d, random = random, covariance = family)
      expect_equal(m$fit$q, K * if (random == 'RIS') 2L else 1L)
      expect_true(all(is.finite(m$fit$theta)))
      expect_true(min(eigen(m$fit$Omega, symmetric = TRUE, only.values = TRUE)$values) > 0)
      expect_identical(m$fit$nE, 0L)
    }
  }
  trend <- fit_no_lts(no_lts_fixture(35L, K = 5L), covariance_time = 'log-linear')
  expect_length(trend$fit$omega_trend$slope, 5L)
  expect_length(trend$fit$residual_trend$slope, 5L)
  expect_null(trend$fit$tail_covariance_u)
  expect_null(trend$fit$tail_residual_u)
  hfs <- sbjm_fit(no_lts_fixture(40L), lts = FALSE, survival_model = 'weibull',
    df = 4L, quad_order = 8L, smoothing = 'hfs', maxit = 20L, hfs_maxit = 2L)
  expect_true(all(is.finite(hfs$fit$lambda)))
  expect_identical(hfs$fit$nE, 0L)
})

test_that('explicit LTS and saved legacy objects preserve the default scientific outputs', {
  d <- prepare_fixture(24L)
  a <- sbjm_fit(d, tau = 6, df = 4L, n_int = 2L, maxit = 2L, smoothing = 'fixed')
  b <- sbjm_fit(d, tau = 6, df = 4L, n_int = 2L, maxit = 2L, smoothing = 'fixed', lts = TRUE)
  expect_identical(a$fit$theta, b$fit$theta)
  expect_identical(a$fit$loglik, b$fit$loglik)
  expect_identical(a$fit$qualified, b$fit$qualified)
  p <- as.data.frame(predict(a, landmark = 1, horizon = 1))
  expect_identical(p, as.data.frame(predict(b, landmark = 1, horizon = 1)))
  a$fit$lts <- NULL; a$specification$lts <- NULL
  expect_identical(p, as.data.frame(predict(a, landmark = 1, horizon = 1)))
})
