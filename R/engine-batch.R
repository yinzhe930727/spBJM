.sbjm_stop <- function(...) {
  stop(..., call. = FALSE)
}

.sbjm_check_scalar <- function(value, label, positive = FALSE) {
  value <- as.numeric(value)
  if (length(value) != 1L || !is.finite(value) ||
      (positive && value <= 0)) {
    .sbjm_stop(label, " must be one finite",
                 if (positive) " positive" else "", " value.")
  }
  value
}

.sbjm_check_vector <- function(value, n, label,
                                 positive = FALSE,
                                 nonnegative = FALSE) {
  value <- as.numeric(value)
  if (length(value) != n || any(!is.finite(value)) ||
      (positive && any(value <= 0)) ||
      (nonnegative && any(value < 0))) {
    .sbjm_stop(label, " must contain ", n, " finite",
                 if (positive) " positive" else "",
                 if (nonnegative) " non-negative" else "",
                 " values.")
  }
  value
}

.sbjm_check_matrix <- function(value, n, m, label) {
  if (!is.matrix(value) || !is.numeric(value) ||
      nrow(value) != n || ncol(value) != m || any(!is.finite(value))) {
    .sbjm_stop(label, " must be a finite ", n, " by ", m, " matrix.")
  }
  if (!is.double(value)) storage.mode(value) <- "double"
  value
}

.sbjm_check_square_symmetric <- function(value, q, label) {
  value <- .sbjm_check_matrix(value, q, q, label)
  tolerance <- sqrt(.Machine$double.eps) * max(1, max(abs(value)))
  if (max(abs(value - t(value))) > tolerance) {
    .sbjm_stop(label, " must be symmetric.")
  }
  value
}

.sbjm_check_state <- function(state, q, K, label) {
  if (!is.list(state)) {
    .sbjm_stop(label, " must be a covariance-state list.")
  }
  list(
    Oinv = .sbjm_check_square_symmetric(
      state$Oinv, q, paste0(label, " Oinv")
    ),
    logdetO = .sbjm_check_scalar(
      state$logdetO, paste0(label, " logdetO")
    ),
    rvar = .sbjm_check_vector(
      state$rvar, K, paste0(label, " residual variance"), positive = TRUE
    )
  )
}

.sbjm_check_theta <- function(theta, n, label) {
  theta <- as.numeric(theta)
  if (length(theta) != n || any(!is.finite(theta))) {
    .sbjm_stop(label, " must contain ", n, " finite coefficients.")
  }
  theta
}


.sbjm_batch_data <- function(sdat, support, Zlist, Bf, A, K, q, nD, nE) {
  K <- as.integer(K)
  q <- as.integer(q)
  nD <- as.integer(nD)
  nE <- as.integer(nE)
  designs <- Filter(Negate(is.null), A)
  M <- if (length(designs)) ncol(designs[[1L]]) else 0L
  if (length(M) != 1L || M < 1L || nD < 1L || nD %% M != 0L ||
      !nE %in% c(0L, M)) {
    .sbjm_stop("finite coefficients must match the base design; LTS count must be zero or its width.")
  }
  df <- as.integer(nD %/% M)
  N <- length(sdat)
  if (!is.list(support) || !is.list(support$nodes) ||
      length(support$nodes) != N || length(support$tail) != N) {
    .sbjm_stop("support must carry nodes and tail entries for all ", N,
                 " subjects.")
  }
  keep <- integer(0)
  subjects <- list()
  for (i in seq_len(N)) {
    sd <- sdat[[i]]
    if (is.null(sd)) next
    label <- paste0("subject ", i)
    y <- .sbjm_check_vector(sd$y, length(sd$y), paste0(label, " y"))
    n <- length(y)
    if (n < 1L) .sbjm_stop(label, " has no observations.")
    Z <- .sbjm_check_matrix(Zlist[[i]], n, q, paste0(label, " Z"))
    mk <- as.integer(sd$mk)
    if (length(mk) != n || anyNA(mk) || any(mk < 1L) || any(mk > K)) {
      .sbjm_stop(label, " mk must contain ", n,
                   " marker indices in 1..", K, ".")
    }
    nodes <- support$nodes[[i]]
    prior <- .sbjm_check_vector(
      nodes$p, length(nodes$p), paste0(label, " node priors"),
      nonnegative = TRUE
    )
    nf <- length(prior)
    node_time <- .sbjm_check_vector(
      nodes$u, nf, paste0(label, " node times")
    )
    Ai <- .sbjm_check_matrix(A[[i]], n, M, paste0(label, " base design"))
    Bfi <- Bf[[i]]
    if (nf > 0L) {
      if (!is.list(Bfi) || length(Bfi) != nf) {
        .sbjm_stop(label, " finite bases do not match its ", nf,
                     " support nodes.")
      }
      Bfi <- lapply(seq_len(nf), function(k) {
        .sbjm_check_vector(Bfi[[k]], df,
                           paste0(label, " finite basis ", k))
      })
    } else {
      Bfi <- list()
    }
    tail_prior <- .sbjm_check_scalar(
      support$tail[i], paste0(label, " tail prior")
    )
    if (nE == 0L && tail_prior != 0) {
      .sbjm_stop("no-LTS batches cannot contain aggregate tail mass.")
    }
    if (tail_prior < 0) {
      .sbjm_stop(label, " tail prior must be non-negative.")
    }
    if (nf == 0L && tail_prior <= 0) {
      .sbjm_stop(label, " has no mixture component.")
    }
    if (sum(prior) + tail_prior <= 0) {
      .sbjm_stop(label, " has zero total prior mass.")
    }
    keep <- c(keep, i)
    subjects[[length(subjects) + 1L]] <- list(
      y = y,
      Z = Z,
      mk = mk,
      A = Ai,
      Bf = Bfi,
      u = node_time,
      p = prior,
      tail = tail_prior
    )
  }
  if (!length(keep)) {
    .sbjm_stop("sdat contains no usable subjects.")
  }
  list(
    subjects = subjects,
    keep = keep,
    N = N,
    K = K,
    q = q,
    nD = nD,
    nE = nE,
    df = df
  )
}

.sbjm_covariance_states <- function(z, cfg) {
  build_state <- function(omega_spec, residual_spec, label,
                          omega_trend = NULL, omega_u = NULL,
                          residual_trend = NULL, residual_u = NULL) {
    Omega <- sbjm_Omega(omega_spec, u = omega_u, trend = omega_trend)
    if (!identical(dim(Omega), c(cfg$q, cfg$q))) {
      .sbjm_stop(label, " covariance does not match the random design.")
    }
    cO <- chol(Omega)
    variance <- residual_spec$variance
    if (!is.null(residual_trend)) {
      variance <- variance * exp(residual_trend$slope * residual_u)
    }
    rvar <- if (cfg$residual_family == "COMMON") {
      rep(variance[1L], cfg$K)
    } else {
      as.numeric(variance)
    }
    .sbjm_check_state(
      list(
        Oinv = chol2inv(cO),
        logdetO = 2 * sum(log(diag(cO))),
        rvar = rvar
      ),
      cfg$q,
      cfg$K,
      label
    )
  }
  if (cfg$nE == 0L) {
    # Native ABI retains an unused tail state; no tail parameter is estimated.
    finite <- build_state(z$omega, z$residual, "finite state")
    return(list(finite = finite, lts = finite,
                nr = if (cfg$residual_family == "COMMON") 1L else cfg$K))
  }
  omega_tail_spec <- if (cfg$omega_sharing == "SEPARATE") {
    z$omega_lts
  } else {
    z$omega
  }
  residual_tail_spec <- if (cfg$residual_sharing == "SEPARATE") {
    z$residual_lts
  } else {
    z$residual
  }
  list(
    finite = build_state(z$omega, z$residual, "finite state"),
    lts = build_state(
      omega_tail_spec,
      residual_tail_spec,
      "LTS state",
      omega_trend = if (cfg$omega_sharing == "SHARED") {
        z$omega_trend
      } else {
        NULL
      },
      omega_u = cfg$tail_covariance_u,
      residual_trend = if (cfg$residual_sharing == "SHARED") {
        z$residual_trend
      } else {
        NULL
      },
      residual_u = cfg$tail_residual_u
    ),
    nr = if (cfg$residual_family == "COMMON") 1L else cfg$K
  )
}


.sbjm_batch_r <- function(batch, states, theta_finite, theta_tail,
                           compute_mean = FALSE, compute_variance = FALSE,
                           omega_trend = NULL, residual_trend = NULL) {
  nD <- batch$nD
  nE <- batch$nE
  q <- batch$q
  K <- batch$K
  df <- batch$df
  nr <- states$nr
  log2pi <- log(2 * pi)
  weight_floor <- 1e-10
  trend_active <- !is.null(omega_trend) || !is.null(residual_trend)
  coordinate_slope <- numeric(q)
  if (!is.null(omega_trend)) {
    marker_slope <- .sbjm_check_vector(
      omega_trend$slope, K, "omega marker trend"
    )
    if (q %% K != 0L) {
      .sbjm_stop("random-effect dimension must be a multiple of marker count.")
    }
    coordinate_slope <- rep(marker_slope, each = q %/% K)
  }
  residual_slope <- numeric(K)
  if (!is.null(residual_trend)) {
    residual_slope <- as.numeric(residual_trend$slope)
    if (length(residual_slope) == 1L) {
      residual_slope <- rep(residual_slope, K)
    }
    residual_slope <- .sbjm_check_vector(
      residual_slope, K, "residual trend"
    )
  }
  finite_covariance <- function(u) {
    inverse_multiplier <- exp(-0.5 * coordinate_slope * u)
    list(
      Oinv = (inverse_multiplier %o% inverse_multiplier) *
        states$finite$Oinv,
      logdetO = states$finite$logdetO + sum(coordinate_slope) * u,
      rvar = states$finite$rvar * exp(residual_slope * u)
    )
  }

  finite_mean <- function(A, basis, theta) {
    coefficients <- drop(crossprod(matrix(theta, nrow = df), basis))
    drop(A %*% coefficients)
  }

  small_gls <- function(A, Z, st) {
    RA <- A * st$rinv
    Tm <- crossprod(Z, RA)
    list(
      G = crossprod(A, RA) - crossprod(Tm, st$C %*% Tm),
      r = drop(crossprod(A, st$Ry)) - drop(crossprod(Tm, st$cy))
    )
  }

  n_subjects <- length(batch$subjects)
  W <- vector("list", n_subjects)
  wE <- numeric(n_subjects)
  ll_total <- 0
  ll_subject <- numeric(length(batch$subjects))

  if (compute_mean) {
    Aff <- matrix(0, nD, nD)
    bf <- numeric(nD)
    Aee <- matrix(0, nE, nE)
    be <- numeric(nE)
  }
  if (compute_variance) {
    Mb_finite <- matrix(0, q, q)
    Mb_lts <- matrix(0, q, q)
    sw_finite <- 0
    sw_lts <- 0
    num_finite <- numeric(nr)
    den_finite <- numeric(nr)
    num_lts <- numeric(nr)
    den_lts <- numeric(nr)
  }

  for (s in seq_len(n_subjects)) {
    sb <- batch$subjects[[s]]
    y <- sb$y
    Z <- sb$Z
    mk <- sb$mk
    n <- length(y)
    nf <- length(sb$Bf)
    has_tail <- sb$tail > 0

    make_state <- function(cs) {
      rvar_obs <- cs$rvar[mk]
      rinv <- 1 / rvar_obs
      RZ <- Z * rinv
      M <- cs$Oinv + crossprod(Z, RZ)
      cM <- chol((M + t(M)) / 2)
      C <- chol2inv(cM)
      st <- list(
        rinv = rinv,
        logdetR = sum(log(rvar_obs)),
        logdetO = cs$logdetO,
        C = C,
        logdetM = 2 * sum(log(diag(cM)))
      )
      if (compute_mean) {
        st$Ry <- y * rinv
        st$cy <- drop(C %*% crossprod(Z, st$Ry))
      }
      if (compute_variance) {
        st$v <- rowSums((Z %*% C) * Z)
      }
      st
    }
    st_finite <- if (nf > 0L && !trend_active) {
      make_state(states$finite)
    } else {
      NULL
    }
    st_finite_trend <- if (nf > 0L && trend_active) {
      lapply(sb$u, function(u) make_state(finite_covariance(u)))
    } else {
      list()
    }
    st_tail <- if (has_tail) make_state(states$lts) else NULL

    component_ll <- function(mean, st) {
      r <- y - mean
      Rr <- st$rinv * r
      sv <- drop(crossprod(Z, Rr))
      msol <- drop(st$C %*% sv)
      quad <- sum(r * Rr) - sum(sv * msol)
      -0.5 * (n * log2pi + st$logdetR + st$logdetO + st$logdetM + quad)
    }

    lp <- numeric(nf + as.integer(has_tail))
    for (k in seq_len(nf)) {
      mean <- finite_mean(sb$A, sb$Bf[[k]], theta_finite)
      finite_state <- if (trend_active) st_finite_trend[[k]] else st_finite
      value <- component_ll(mean, finite_state)
      if (nE == 0L && !is.finite(value))
        stop("invalid no-LTS component; no mass was discarded.", call. = FALSE)
      lp[k] <- value + log(sb$p[k])
    }
    if (has_tail) {
      lp[nf + 1L] <- component_ll(drop(sb$A %*% theta_tail), st_tail) +
        log(sb$tail)
    }
    mx <- max(lp)
    norm <- mx + log(sum(exp(lp - mx)))
    w <- exp(lp - norm)
    W[[s]] <- if (nf) w[seq_len(nf)] else numeric(0)
    wE[s] <- if (has_tail) w[length(w)] else 0
    ll_total <- ll_total + norm
    ll_subject[s] <- norm

    if (!compute_mean && !compute_variance) next

    gls_finite <- if (compute_mean && nf > 0L && !trend_active) {
      small_gls(sb$A, Z, st_finite)
    } else {
      NULL
    }
    gls_finite_trend <- if (compute_mean && nf > 0L && trend_active) {
      lapply(st_finite_trend, function(st) small_gls(sb$A, Z, st))
    } else {
      list()
    }
    gls_tail <- if (compute_mean && has_tail) {
      small_gls(sb$A, Z, st_tail)
    } else {
      NULL
    }

    accumulate <- function(weight, mean, st, finite_regime,
                           basis = NULL, gls = NULL) {
      if (weight <= weight_floor) return(invisible(NULL))
      if (compute_mean) {
        if (finite_regime) {
          Aff <<- Aff + weight * kronecker(gls$G, tcrossprod(basis))
          bf <<- bf + weight * as.vector(basis %o% gls$r)
        } else {
          Aee <<- Aee + weight * gls$G
          be <<- be + weight * gls$r
        }
      }
      if (compute_variance) {
        r <- y - mean
        Rr <- st$rinv * r
        sv <- drop(crossprod(Z, Rr))
        m <- drop(st$C %*% sv)
        second <- st$C + tcrossprod(m)
        e <- r - drop(Z %*% m)
        expected_square <- e^2 + st$v
        if (nr == 1L) {
          contribution_num <- sum(expected_square)
          contribution_den <- length(expected_square)
        } else {
          marker <- factor(mk, levels = seq_len(K))
          contribution_num <- as.numeric(tapply(
            expected_square, marker, sum, default = 0
          ))
          contribution_den <- as.numeric(table(marker))
        }
        if (finite_regime) {
          Mb_finite <<- Mb_finite + weight * second
          sw_finite <<- sw_finite + weight
          num_finite <<- num_finite + weight * contribution_num
          den_finite <<- den_finite + weight * contribution_den
        } else {
          Mb_lts <<- Mb_lts + weight * second
          sw_lts <<- sw_lts + weight
          num_lts <<- num_lts + weight * contribution_num
          den_lts <<- den_lts + weight * contribution_den
        }
      }
      invisible(NULL)
    }

    for (k in seq_len(nf)) {
      finite_state <- if (trend_active) st_finite_trend[[k]] else st_finite
      finite_gls <- if (trend_active) gls_finite_trend[[k]] else gls_finite
      accumulate(
        w[k],
        finite_mean(sb$A, sb$Bf[[k]], theta_finite),
        finite_state,
        TRUE,
        basis = sb$Bf[[k]],
        gls = finite_gls
      )
    }
    if (has_tail) {
      accumulate(
        wE[s],
        drop(sb$A %*% theta_tail),
        st_tail,
        FALSE,
        gls = gls_tail
      )
    }
  }

  result <- list(ll = ll_total, W = W, wE = wE)
  if (nE == 0L) result$ll_subject <- ll_subject
  if (compute_mean) {
    result$Aff <- Aff
    result$bf <- bf
    result$Aee <- Aee
    result$be <- be
  }
  if (compute_variance) {
    result$Mb_finite <- Mb_finite
    result$Mb_lts <- Mb_lts
    result$sw_finite <- sw_finite
    result$sw_lts <- sw_lts
    result$num_finite <- num_finite
    result$den_finite <- den_finite
    result$num_lts <- num_lts
    result$den_lts <- den_lts
  }
  result
}


.sbjm_engine <- function(cfg, sdat, support,
                          backend = c("compiled", "reference")) {
  backend <- match.arg(backend)
  kernel <- if (backend == "compiled") cpp_sbjm_batch else NULL
  batch <- .sbjm_batch_data(
    sdat, support, cfg$Zlist, cfg$Bf, cfg$A,
    K = cfg$K, q = cfg$q, nD = cfg$nD, nE = cfg$nE
  )
  pass <- function(z, compute_mean = FALSE, compute_variance = FALSE) {
    states <- .sbjm_covariance_states(z, cfg)
    omega_trend_active <- !is.null(z$omega_trend)
    residual_trend_active <- !is.null(z$residual_trend)
    trend_active <- omega_trend_active || residual_trend_active
    theta_finite <- .sbjm_check_theta(
      z$theta[seq_len(cfg$nD)], cfg$nD, "finite theta"
    )
    theta_tail <- .sbjm_check_theta(
      z$theta[cfg$nD + seq_len(cfg$nE)], cfg$nE, "tail theta"
    )
    raw <- if (!is.null(kernel)) {
      kernel(
        batch$subjects,
        states$finite$Oinv, states$finite$logdetO, states$finite$rvar,
        states$lts$Oinv, states$lts$logdetO, states$lts$rvar,
        theta_finite, theta_tail,
        states$nr,
        isTRUE(compute_mean), isTRUE(compute_variance) && !trend_active,
        omega_trend_active,
        if (omega_trend_active) {
          .sbjm_check_vector(z$omega_trend$slope, cfg$K,
                             "omega marker trend")
        } else {
          numeric(cfg$K)
        },
        residual_trend_active,
        if (residual_trend_active) {
          rep(as.numeric(z$residual_trend$slope), length.out = cfg$K)
        } else {
          numeric(cfg$K)
        }
      )
    } else {
      .sbjm_batch_r(
        batch, states, theta_finite, theta_tail,
        compute_mean = compute_mean,
        compute_variance = compute_variance && !trend_active,
        omega_trend = z$omega_trend,
        residual_trend = z$residual_trend
      )
    }
    W <- vector("list", batch$N)
    wE <- numeric(batch$N)
    W[batch$keep] <- lapply(raw$W, as.numeric)
    wE[batch$keep] <- as.numeric(raw$wE)
    out <- list(ll = raw$ll, W = W, wE = wE)
    if (cfg$nE == 0L) {
      out$ll_subject <- rep(NA_real_, batch$N)
      out$ll_subject[batch$keep] <- raw$ll_subject
    }
    if (compute_mean) {
      out$Aff <- raw$Aff
      out$bf <- as.numeric(raw$bf)
      out$Aee <- raw$Aee
      out$be <- as.numeric(raw$be)
    }
    if (compute_variance && !trend_active) {
      out$Mb_finite <- raw$Mb_finite
      out$Mb_lts <- raw$Mb_lts
      out$sw_finite <- as.numeric(raw$sw_finite)
      out$sw_lts <- as.numeric(raw$sw_lts)
      out$num_finite <- as.numeric(raw$num_finite)
      out$den_finite <- as.numeric(raw$den_finite)
      out$num_lts <- as.numeric(raw$num_lts)
      out$den_lts <- as.numeric(raw$den_lts)
    }
    out
  }
  list(pass = pass)
}

.sbjm_covariance_update <- function(z, pv, cfg) {
  current_omega_lts <- if (is.null(z$omega_lts)) z$omega else z$omega_lts
  current_residual_lts <- if (is.null(z$residual_lts)) {
    z$residual
  } else {
    z$residual_lts
  }
  update_omega <- function(moment, weight, current) {
    if (!is.finite(weight) || weight <= 1e-10) return(current)
    cfg$omega_update(moment / weight, current)
  }
  update_residual <- function(numerator, denominator, current) {
    variance <- current$variance
    estimable <- is.finite(denominator) & denominator > 1e-10
    variance[estimable] <- pmax(
      numerator[estimable] / denominator[estimable],
      1e-8
    )
    list(family = cfg$residual_family, variance = variance)
  }
  if (cfg$omega_sharing == "SHARED") {
    omega_updated <- update_omega(
      pv$Mb_finite + pv$Mb_lts,
      pv$sw_finite + pv$sw_lts,
      z$omega
    )
    omega_lts_updated <- omega_updated
  } else {
    omega_updated <- update_omega(pv$Mb_finite, pv$sw_finite, z$omega)
    omega_lts_updated <- update_omega(
      pv$Mb_lts, pv$sw_lts, current_omega_lts
    )
  }
  if (cfg$residual_sharing == "SHARED") {
    residual_updated <- update_residual(
      pv$num_finite + pv$num_lts,
      pv$den_finite + pv$den_lts,
      z$residual
    )
    residual_lts_updated <- residual_updated
  } else {
    residual_updated <- update_residual(
      pv$num_finite, pv$den_finite, z$residual
    )
    residual_lts_updated <- update_residual(
      pv$num_lts, pv$den_lts, current_residual_lts
    )
  }
  list(
    omega = omega_updated,
    omega_lts = omega_lts_updated,
    residual = residual_updated,
    residual_lts = residual_lts_updated
  )
}


.sbjm_frontend_require <- function(package) {
  if (!requireNamespace(package, quietly = TRUE)) {
    stop("the Spline BJM front-end requires the '", package, "' package.",
         call. = FALSE)
  }
}

.sbjm_frontend_check_columns <- function(table, columns, label) {
  missing_columns <- setdiff(columns, names(table))
  if (length(missing_columns)) {
    stop(label, " is missing columns: ",
         paste(missing_columns, collapse = ", "), ".", call. = FALSE)
  }
  invisible(NULL)
}
