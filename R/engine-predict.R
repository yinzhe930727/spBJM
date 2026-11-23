.sbjm_prediction_kernel <- function(fit) {
  K <- fit$K
  p <- fit$p
  random <- if (is.null(fit$random)) "RI" else toupper(fit$random)
  q <- if (random == "RI") K else 2L * K
  omega_finite <- if (is.null(fit$omega)) {
    list(family = "HCS", sd = fit$sb, rho = fit$rho)
  } else {
    fit$omega
  }
  omega_lts <- if (!is.null(fit$omega_by_regime$lts)) {
    fit$omega_by_regime$lts
  } else if (!is.null(fit$omega_lts)) {
    fit$omega_lts
  } else {
    omega_finite
  }
  residual_finite <- if (is.null(fit$residual)) {
    list(family = "MARKER_DIAG", variance = fit$sig2)
  } else {
    fit$residual
  }
  residual_lts <- if (!is.null(fit$residual_by_regime$lts)) {
    fit$residual_by_regime$lts
  } else if (!is.null(fit$residual_lts)) {
    fit$residual_lts
  } else {
    residual_finite
  }
  omega_trend <- fit$omega_trend
  residual_trend <- fit$residual_trend
  omega_sharing <- if (is.null(fit$omega_by_regime$sharing)) {
    "SHARED"
  } else {
    fit$omega_by_regime$sharing
  }
  residual_sharing <- if (is.null(fit$residual_by_regime$sharing)) {
    "SHARED"
  } else {
    fit$residual_by_regime$sharing
  }

  random_design <- function(sd) {
    n <- length(sd$y)
    Z <- matrix(0, n, q)
    if (random == "RI") {
      Z[cbind(seq_len(n), sd$mk)] <- 1
    } else if (random == "RIS") {
      Z[cbind(seq_len(n), 2L * sd$mk - 1L)] <- 1
      Z[cbind(seq_len(n), 2L * sd$mk)] <- sd$t
    } else {
      stop("fit contains an unknown random-effect design.")
    }
    Z
  }

  trend_variance <- function(variance, trend, u) {
    if (is.null(trend)) return(variance)
    slope <- as.numeric(trend$slope)
    if (length(slope) == 1L) {
      slope <- rep(slope, length(variance))
    }
    if (length(slope) != length(variance) || any(!is.finite(slope))) {
      stop("residual trend slope has the wrong length.")
    }
    if (length(u) != 1L || !is.finite(u))
      stop("residual trend requires one finite Ttilde value.")
    .sbjm_check_original_trend(trend)
    variance * exp(slope * u)
  }

  component_u <- function(u, regime, trend, tail_u, label) {
    if (regime != "tail" || is.null(trend)) return(u)
    if (length(tail_u) != 1L || !is.finite(tail_u)) {
      stop(
        "Ttilde-dependent ",
        label,
        " in the LTS regime requires an explicit finite tail policy."
      )
    }
    tail_u
  }

  component_state <- function(u, regime) {
    if (regime == "tail" && identical(fit$lts, FALSE))
      stop("a no-LTS model has no aggregate tail component.", call. = FALSE)
    omega_component_trend <- if (regime == "tail" &&
                                 omega_sharing == "SEPARATE") {
      NULL
    } else {
      omega_trend
    }
    residual_component_trend <- if (regime == "tail" &&
                                    residual_sharing == "SEPARATE") {
      NULL
    } else {
      residual_trend
    }
    omega_u <- component_u(
      u,
      regime,
      omega_component_trend,
      fit$tail_covariance_u,
      "random-effect covariance"
    )
    residual_tail_u <- if (is.null(fit$tail_residual_u)) {
      fit$tail_covariance_u
    } else {
      fit$tail_residual_u
    }
    residual_u <- component_u(
      u,
      regime,
      residual_component_trend,
      residual_tail_u,
      "residual variance"
    )
    omega_spec <- if (regime == "tail") omega_lts else omega_finite
    residual_spec <- if (regime == "tail") {
      residual_lts
    } else {
      residual_finite
    }
    Omega <- sbjm_Omega(
      omega_spec,
      u = omega_u,
      trend = omega_component_trend
    )
    base_variance <- trend_variance(
      residual_spec$variance,
      residual_component_trend,
      residual_u
    )
    if (!residual_spec$family %in% c("COMMON", "MARKER_DIAG")) {
      stop("fit contains an unknown residual variance structure.")
    }
    cO <- chol(Omega)
    list(Omega = Omega, Oinv = chol2inv(cO),
         logdetO = 2 * sum(log(diag(cO))),
         variance = base_variance, family = residual_spec$family)
  }

  component_piece <- function(sd, Z, r, state) {
    R <- if (state$family == "COMMON") {
      rep(state$variance[1L], length(sd$y))
    } else {
      state$variance[sd$mk]
    }
    sbjm_pieces(
      r,
      Z,
      R,
      state$Omega,
      state$Oinv,
      state$logdetO
    )
  }

  list(random_design = random_design, component_state = component_state,
       component_piece = component_piece)
}

.sbjm_risk_core <- function(fit, sdat, subject, survfit_obj, s, horizons,
                      step = 0.25, quad_order = NULL) {
  if (identical(fit$lts, FALSE)) {
    if (is.null(quad_order)) quad_order <- fit$quadrature$order
    return(.sbjm_risk_no_lts(fit, sdat, subject, survfit_obj, s, horizons, quad_order))
  }
  tau <- fit$tau
  if (!is.finite(s) || s < 0 || s >= tau) {
    stop("Two-part prediction requires 0 <= s < tau.")
  }
  if (!length(horizons) ||
      any(!is.finite(horizons)) ||
      any(horizons <= 0) ||
      any(s + horizons > tau + 1e-12)) {
    stop(
      "Two-part event-risk prediction requires positive horizons ",
      "with s + horizon <= tau."
    )
  }
  K <- fit$K
  p <- fit$p
  kernel <- .sbjm_prediction_kernel(fit)
  random_design <- kernel$random_design
  component_state <- kernel$component_state
  component_piece <- kernel$component_piece

  out <- matrix(
    NA_real_,
    length(sdat),
    length(horizons),
    dimnames = list(names(sdat), paste0("h", horizons))
  )
  regular <- seq(s, tau, by = step)
  if (tail(regular, 1L) < tau) {
    regular <- c(regular, tau)
  }
  edge <- sort(unique(c(s, tau, s + horizons, regular)))
  edge <- edge[edge >= s & edge <= tau]
  a <- head(edge, -1L)
  b <- tail(edge, -1L)
  mid <- (a + b) / 2
  baseline_hazard <- survival::basehaz(survfit_obj, centered = FALSE)
  theta_finite <- matrix(
    fit$theta[seq_len(fit$nD)],
    nrow = fit$df,
    ncol = fit$nE
  )
  basis_mid <- lapply(mid, function(u) as.numeric(fit$Bfun(u)))
  coefficient_mid <- lapply(
    basis_mid,
    function(basis) drop(crossprod(theta_finite, basis))
  )
  finite_state <- lapply(mid, component_state, regime = "finite")
  tail_state <- component_state(NA_real_, "tail")
  S_all <- sbjm_surv(survfit_obj, subject, c(a, b, tau),
                     baseline_hazard = baseline_hazard)

  for (i in seq_along(sdat)) {
    sd <- sdat[[i]]
    if (is.null(sd) || !length(sd$y)) next
    Z <- random_design(sd)
    S <- S_all[i, ]
    Sa <- S[seq_along(a)]
    Sb <- S[length(a) + seq_along(b)]
    Stau <- S[2L * length(a) + 1L]
    mass <- pmax(Sa - Sb, 0)
    mtail <- Stau

    XE <- sbjm_X_tail(sd, K, p)
    lf <- vapply(seq_along(mid), function(k) {
      mean <- XE %*% coefficient_mid[[k]]
      r <- drop(sd$y - mean)
      component_piece(sd, Z, r, finite_state[[k]])$ll
    }, numeric(1))
    lE <- component_piece(
      sd,
      Z,
      drop(sd$y - XE %*% fit$theta[fit$nD + seq_len(fit$nE)]),
      tail_state
    )$ll

    lw <- c(
      lf + log(mass),
      lE + log(mtail)
    )
    mx <- max(lw)
    w <- exp(lw - mx)
    total <- sum(w)
    for (j in seq_along(horizons)) {
      in_horizon <- b <= s + horizons[j]
      out[i, j] <- min(
        max(sum(w[seq_along(mid)][in_horizon]) / total, 0),
        1
      )
    }
  }
  out
}
