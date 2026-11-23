test_that("registered kernels agree with dense Gaussian algebra", {
  set.seed(22)
  n <- 9L
  q <- 3L
  p <- 7L
  r <- stats::rnorm(n)
  y <- stats::rnorm(n)
  Z <- matrix(stats::rnorm(n * q), n, q)
  X <- matrix(stats::rnorm(n * p), n, p)
  R <- stats::runif(n, 0.5, 1.5)
  root <- matrix(stats::rnorm(q * q), q, q)
  Omega <- tcrossprod(root) + diag(q)
  Oinv <- solve(Omega)
  result <- splineBJM:::cpp_sbjm_gaussian_kernel(
    r, Z, R, Oinv, as.numeric(determinant(Omega, logarithm = TRUE)$modulus)
  )
  V <- Z %*% Omega %*% t(Z) + diag(R)
  expect_equal(result$ll, as.numeric(-0.5 * (n * log(2 * pi) +
    determinant(V, logarithm = TRUE)$modulus + crossprod(r, solve(V, r)))),
    tolerance = 1e-11)
  expect_equal(result$C, solve(Oinv + crossprod(Z, Z / R)),
               tolerance = 1e-11)
  gls <- splineBJM:::cpp_sbjm_gls_kernel(X, y, Z, result$Rinv, result$C)
  expect_equal(gls$XtVX, crossprod(X, solve(V, X)), tolerance = 1e-10)
  expect_equal(drop(gls$XtVy), drop(crossprod(X, solve(V, y))),
               tolerance = 1e-10)
})

test_that("six-marker batched kernel agrees with the R oracle", {
  set.seed(24)
  K <- 6L; p <- 1L; q <- K; df <- 4L
  nE <- (2L + p) * K; nD <- df * nE
  sdat <- lapply(seq_len(4L), function(i) list(
    y = stats::rnorm(2L * K), t = rep(c(0, 1), each = K),
    mk = rep(seq_len(K), 2L), x = stats::rnorm(p)
  ))
  support <- list(
    nodes = lapply(seq_along(sdat), function(i) data.table::data.table(
      u = c(2, 5) + i / 10, p = c(0.5, 0.3)
    )),
    tail = rep(0.2, length(sdat))
  )
  basis <- splineBJM:::sbjm_basis_maker(
    range(unlist(lapply(support$nodes, `[[`, "u"))), df
  )
  A <- lapply(sdat, splineBJM:::sbjm_X_tail, K = K, p = p)
  Bf <- lapply(support$nodes, function(nodes) {
    lapply(nodes$u, function(u) as.numeric(basis(u)))
  })
  Z <- lapply(sdat, function(x) {
    out <- matrix(0, length(x$mk), K)
    out[cbind(seq_along(x$mk), x$mk)] <- 1
    out
  })
  cfg <- list(
    K = K, q = q, nD = nD, nE = nE, Zlist = Z, Bf = Bf, A = A,
    omega_sharing = "SHARED", residual_sharing = "SHARED",
    residual_family = "MARKER_DIAG", tail_covariance_u = NULL,
    tail_residual_u = NULL, omega_update = identity
  )
  state <- list(
    theta = stats::rnorm(nD + nE, sd = 0.1),
    omega = list(family = "HCS", sd = seq(0.7, 1.2, length.out = q),
                 rho = 0.1),
    residual = list(family = "MARKER_DIAG",
                    variance = seq(0.6, 1.1, length.out = K)),
    omega_trend = NULL, residual_trend = NULL
  )
  compiled <- splineBJM:::.sbjm_engine(
    cfg, sdat, support, "compiled"
  )$pass(state, compute_mean = TRUE, compute_variance = TRUE)
  reference <- splineBJM:::.sbjm_engine(
    cfg, sdat, support, "reference"
  )$pass(state, compute_mean = TRUE, compute_variance = TRUE)
  expect_equal(compiled, reference, tolerance = 1e-10)
})

test_that("tail design and raw event-time covariance are unchanged", {
  set.seed(23)
  K <- 3L
  p <- 2L
  n <- 11L
  subject <- list(
    y = stats::rnorm(n), mk = sample.int(K, n, replace = TRUE),
    t = stats::runif(n), x = stats::rnorm(p)
  )
  A <- splineBJM:::sbjm_X_tail(subject, K, p)
  expect_identical(dim(A), c(n, K * (2L + p)))

  spec <- list(family = "HCS", sd = c(1, 2), rho = 0.2)
  Omega0 <- splineBJM:::sbjm_Omega(spec)
  expect_equal(
    splineBJM:::sbjm_Omega(spec, u = 3, trend = list(slope = 0.2)),
    exp(0.6) * Omega0, tolerance = 1e-14
  )
  expect_error(
    splineBJM:::sbjm_Omega(
      spec, u = 3, trend = list(slope = 0.2, center = 1)
    ),
    "original, uncentered"
  )
  expect_error(
    splineBJM:::sbjm_Omega(spec, u = 3, trend = list(slope = c(0.2, 0.1))),
    "one finite slope per marker block"
  )
})

test_that("marker log-linear congruence preserves correlations for every family", {
  gamma <- c(0.08, -0.03, 0.02)
  u <- 4
  for (block_size in c(1L, 2L)) {
    q <- 3L * block_size
    lower <- matrix(0, q, q)
    lower[lower.tri(lower)] <- seq(0.03, 0.15, length.out = q * (q - 1) / 2)
    diag(lower) <- seq(0.8, 1.3, length.out = q)
    specifications <- list(
      IND = list(family = "IND", sd = seq(0.7, 1.2, length.out = q)),
      HCS = list(family = "HCS", sd = seq(0.7, 1.2, length.out = q),
                 rho = 0.12),
      UN = list(family = "UN", chol = lower),
      RR_DIAG = list(
        family = "RR_DIAG",
        loadings = matrix(seq(-0.25, 0.3, length.out = q), q, 1L),
        uniqueness_sd = seq(0.6, 1.1, length.out = q)
      )
    )
    multiplier <- exp(0.5 * rep(gamma, each = block_size) * u)
    for (specification in specifications) {
      base <- splineBJM:::sbjm_Omega(specification)
      varying <- splineBJM:::sbjm_Omega(
        specification,
        u = u,
        trend = list(slope = gamma, block_size = block_size)
      )
      expect_equal(varying, (multiplier %o% multiplier) * base,
                   tolerance = 1e-13)
      expect_equal(stats::cov2cor(varying), stats::cov2cor(base),
                   tolerance = 1e-13)
      expect_gt(min(eigen(varying, symmetric = TRUE,
                          only.values = TRUE)$values), 0)
    }
  }
})

test_that("marker-specific trends remain isolated by biomarker", {
  K <- 3L
  u <- 4
  gamma <- c(0, log(2) / u, 0)
  delta <- c(0, log(3) / u, 0)

  for (block_size in c(1L, 2L)) {
    q <- K * block_size
    base <- splineBJM:::sbjm_Omega(list(
      family = "HCS", sd = seq(0.7, 1.2, length.out = q), rho = 0.1
    ))
    varying <- splineBJM:::sbjm_Omega(
      list(family = "HCS", sd = seq(0.7, 1.2, length.out = q), rho = 0.1),
      u = u,
      trend = list(slope = gamma, block_size = block_size)
    )
    ratio <- diag(varying) / diag(base)
    expect_equal(
      ratio,
      rep(c(1, 2, 1), each = block_size),
      tolerance = 1e-13
    )
  }

  expect_equal(
    c(0.8, 1.1, 1.4) * exp(delta * u),
    c(0.8, 3.3, 1.4),
    tolerance = 1e-13
  )
})

test_that("RIS marker trends agree in compiled and reference batch engines", {
  set.seed(25)
  K <- 3L; p <- 1L; q <- 2L * K; df <- 4L
  nE <- (2L + p) * K; nD <- df * nE
  sdat <- lapply(seq_len(3L), function(i) list(
    y = stats::rnorm(2L * K), t = rep(c(0, 1), each = K),
    mk = rep(seq_len(K), 2L), x = stats::rnorm(p)
  ))
  support <- list(
    nodes = lapply(seq_along(sdat), function(i) data.table::data.table(
      u = c(2, 5) + i / 10, p = c(0.5, 0.3)
    )),
    tail = rep(0.2, length(sdat))
  )
  basis <- splineBJM:::sbjm_basis_maker(
    range(unlist(lapply(support$nodes, `[[`, "u"))), df
  )
  A <- lapply(sdat, splineBJM:::sbjm_X_tail, K = K, p = p)
  Bf <- lapply(support$nodes, function(nodes) {
    lapply(nodes$u, function(u) as.numeric(basis(u)))
  })
  Z <- lapply(sdat, function(x) {
    out <- matrix(0, length(x$mk), q)
    out[cbind(seq_along(x$mk), 2L * x$mk - 1L)] <- 1
    out[cbind(seq_along(x$mk), 2L * x$mk)] <- x$t
    out
  })
  cfg <- list(
    K = K, q = q, nD = nD, nE = nE, Zlist = Z, Bf = Bf, A = A,
    omega_sharing = "SHARED", residual_sharing = "SHARED",
    residual_family = "MARKER_DIAG", tail_covariance_u = 6,
    tail_residual_u = 6, omega_update = identity
  )
  state <- list(
    theta = stats::rnorm(nD + nE, sd = 0.1),
    omega = list(
      family = "RR_DIAG",
      loadings = matrix(seq(-0.2, 0.3, length.out = q), q, 1L),
      uniqueness_sd = seq(0.7, 1.1, length.out = q)
    ),
    residual = list(family = "MARKER_DIAG",
                    variance = seq(0.6, 1, length.out = K)),
    omega_trend = list(slope = c(0.03, -0.02, 0.01), block_size = 2L),
    residual_trend = list(slope = c(-0.01, 0.02, 0.005))
  )
  state$omega_lts <- state$omega
  state$residual_lts <- state$residual
  compiled <- splineBJM:::.sbjm_engine(
    cfg, sdat, support, "compiled"
  )$pass(state, compute_mean = TRUE, compute_variance = TRUE)
  reference <- splineBJM:::.sbjm_engine(
    cfg, sdat, support, "reference"
  )$pass(state, compute_mean = TRUE, compute_variance = TRUE)
  expect_equal(compiled, reference, tolerance = 1e-10)
})
