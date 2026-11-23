test_that("batch passes preserve the node-wise R oracle at support boundaries", {
  set.seed(260907)
  for (K in c(1L, 3L)) for (block in c(1L, 2L)) {
    p <- 1L; df <- 4L; q <- K * block; nE <- 3L * K
    sdat <- lapply(c(3L, 4L, 5L), function(visits) list(
      y = rnorm(visits * K), t = rep(seq(0, 1, length.out = visits), each = K),
      mk = rep(seq_len(K), visits), x = 0.3
    ))
    support <- list(nodes = list(
      data.frame(u = numeric(), p = numeric()),
      data.frame(u = 3, p = 1),
      data.frame(u = seq(2, 6, length.out = 9L),
                 p = c(0, 1e-15, rep(0.1, 7L)))
    ), tail = c(1, 0, 0.3))
    basis <- splineBJM:::sbjm_basis_maker(c(2, 6), df)
    cfg <- list(K = K, q = q, nD = df * nE, nE = nE,
      A = lapply(sdat, splineBJM:::sbjm_X_tail, K = K, p = p),
      Bf = lapply(support$nodes, function(nodes) lapply(nodes$u, basis)),
      Zlist = lapply(sdat, function(x) {
        Z <- matrix(0, length(x$y), q)
        Z[cbind(seq_along(x$y), block * (x$mk - 1L) + 1L)] <- 1
        if (block == 2L) Z[cbind(seq_along(x$y), block * x$mk)] <- x$t
        Z
      }), omega_sharing = "SEPARATE", residual_sharing = "SEPARATE",
      residual_family = "MARKER_DIAG", tail_covariance_u = 6,
      tail_residual_u = 6)
    state <- list(theta = rnorm(df * nE + nE, sd = 0.1),
      omega = list(family = "IND", sd = rep(0.8, q)),
      omega_lts = list(family = "IND", sd = rep(1.1, q)),
      residual = list(family = "MARKER_DIAG", variance = rep(0.7, K)),
      residual_lts = list(family = "MARKER_DIAG", variance = rep(1.2, K)))
    compiled <- splineBJM:::.sbjm_engine(cfg, sdat, support, "compiled")$pass
    reference <- splineBJM:::.sbjm_engine(cfg, sdat, support, "reference")$pass
    for (trend in c(FALSE, TRUE)) {
      state$omega_trend <- if (trend) list(slope = rep(0.03, K)) else NULL
      state$residual_trend <- if (trend) list(slope = rep(-0.02, K)) else NULL
      for (mean in c(FALSE, TRUE)) for (variance in c(FALSE, TRUE)) {
        actual <- compiled(state, mean, variance)
        expected <- reference(state, mean, variance)
        expect_equal(actual, expected, tolerance = 1e-10)
        expect_identical(actual, compiled(state, mean, variance))
        expect_lt(actual$W[[3L]][2L], 1e-10)
      }
    }
  }
})
