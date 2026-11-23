test_that("zero survival mass cannot gain posterior probability", {
  survival_data <- data.frame(fup = c(1.5, 2.5, 3.5), event = c(1, 1, 0))
  survival <- survival::coxph(survival::Surv(fup, event) ~ 1,
                             data = survival_data)
  basis <- splineBJM:::sbjm_basis_maker(c(0, 2), df = 4L)
  u <- seq(0, 2, length.out = 4L)
  coefficient <- solve(basis(u), 100 * (u - 0.5))
  fit <- list(tau = 2, K = 1L, p = 0L, random = "RI", df = 4L,
    nD = 8L, nE = 2L, Bfun = basis,
    theta = c(coefficient, rep(0, 4L), 100, 0),
    omega = list(family = "IND", sd = 1),
    residual = list(family = "MARKER_DIAG", variance = 1))
  history <- list(a = list(y = 0, t = 0, mk = 1L, x = numeric()))
  subject <- data.frame(fup = 4, event = 0)
  # There are no survival events before year 1. Even an overwhelmingly larger
  # biomarker likelihood there cannot create positive event probability.
  risk <- splineBJM:::.sbjm_risk_core(fit, history, subject, survival,
                                    s = 0, horizons = c(1, 2), step = 1)
  expect_identical(unname(risk[1, 1]), 0)
  # Later finite and tail means/covariances coincide, so likelihood cancels.
  expected <- 1 - exp(-1 / 3)
  expect_lt(abs(risk[1, 2] - expected), 1e-12)
})
