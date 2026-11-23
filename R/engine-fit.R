.sbjm_fixed_cycle_iterations <- function(fit) nrow(fit$trace)

.sbjm_smoothing_groups <- function(markers, scope) {
  roles <- c("intercept", "time", "baseline")
  if (scope == "pooled") return(roles)
  unlist(
    lapply(roles, function(role) paste(role, markers, sep = "::")),
    use.names = FALSE
  )
}

.sbjm_normalize_lambda <- function(lambda, markers, scope, smoothing) {
  roles <- c("intercept", "time", "baseline")
  groups <- .sbjm_smoothing_groups(markers, scope)
  role_vector <- function(value) {
    if (is.null(names(value)) && length(value) == length(roles)) {
      names(value) <- roles
    }
    if (!is.numeric(value) || is.matrix(value) || length(value) != length(roles) ||
        is.null(names(value)) || anyDuplicated(names(value)) ||
        !setequal(names(value), roles)) {
      stop("lambda must give intercept, time, and baseline values.",
           call. = FALSE)
    }
    stats::setNames(as.numeric(value[roles]), roles)
  }

  if (scope == "pooled") {
    value <- role_vector(lambda)
  } else if (is.matrix(lambda)) {
    if (!is.numeric(lambda) || !identical(dim(lambda), c(length(markers), 3L)) ||
        is.null(rownames(lambda)) || anyDuplicated(rownames(lambda)) ||
        !setequal(rownames(lambda), markers) ||
        is.null(colnames(lambda)) || anyDuplicated(colnames(lambda)) ||
        !setequal(colnames(lambda), roles)) {
      stop("marker-specific lambda must be a numeric marker-by-3 matrix ",
           "with marker row names and intercept, time, and baseline columns.",
           call. = FALSE)
    }
    matrix_value <- lambda[markers, roles, drop = FALSE]
    value <- stats::setNames(as.numeric(matrix_value), groups)
  } else if (is.numeric(lambda) && length(lambda) == length(groups) &&
             !is.null(names(lambda)) && !anyDuplicated(names(lambda)) &&
             setequal(names(lambda), groups)) {
    value <- stats::setNames(as.numeric(lambda[groups]), groups)
  } else {
    common <- role_vector(lambda)
    value <- stats::setNames(rep(common, each = length(markers)), groups)
  }

  if (any(!is.finite(value)) || any(value < 0) ||
      (smoothing == "hfs" && any(value <= 0))) {
    stop("lambda values must be finite and nonnegative (positive for HFS).",
         call. = FALSE)
  }
  value
}

.sbjm_lambda_by_marker <- function(lambda, markers, scope) {
  roles <- c("intercept", "time", "baseline")
  if (scope == "pooled") {
    value <- matrix(
      rep(lambda[roles], each = length(markers)),
      nrow = length(markers), dimnames = list(markers, roles)
    )
  } else {
    groups <- .sbjm_smoothing_groups(markers, scope)
    value <- matrix(
      lambda[groups], nrow = length(markers),
      dimnames = list(markers, roles)
    )
  }
  storage.mode(value) <- "double"
  value
}

.sbjm_hfs_transaction <- function(fit, lambda, candidate_fit,
                                  candidate_lambda) {
  if (!isTRUE(candidate_fit$converged)) {
    return(list(fit = fit, lambda = lambda, committed = FALSE))
  }
  list(fit = candidate_fit, lambda = candidate_lambda, committed = TRUE)
}

.sbjm_fit_core <- function(sdat, support, markers, baseline, tau,
                     df = 5L,
                     lambda = c(intercept = 10, time = 10, baseline = 10),
                     smoothing = c("hfs", "fixed"),
                     smoothing_scope = c("pooled", "marker"), maxit = 80L,
                     tol = 1e-4, hfs_maxit = 60L, verbose = TRUE,
                     random = "RI",
                     omega = list(family = "HCS"),
                     residual = list(family = "MARKER_DIAG"),
                     mean_constraint = c("none", "constant_shared"),
                     theta_start = NULL, mean_map = NULL,
                     basis_boundary = NULL, lts = TRUE,
                     basis_extension = c("clamp", "linear")) {

  if (!is.logical(lts) || length(lts) != 1L || is.na(lts))
    stop("lts must be TRUE or FALSE.", call. = FALSE)
  basis_extension <- match.arg(basis_extension)
  if (!lts && (!is.null(tau) || any(support$tail != 0)))
    stop("no-LTS fitting requires tau = NULL and zero aggregate tail mass.", call. = FALSE)
  smoothing <- match.arg(smoothing, c("hfs", "fixed"))
  smoothing_scope <- match.arg(smoothing_scope, c("pooled", "marker"))
  mean_constraint <- match.arg(mean_constraint)
  if (mean_constraint != "none" && smoothing != "fixed") {
    stop("constrained means require fixed smoothing.", call. = FALSE)
  }
  K <- length(markers)
  p <- length(baseline)
  random <- toupper(match.arg(toupper(random), c("RI", "RIS")))
  q <- if (random == "RI") K else 2L * K

  normalize_family <- function(value, aliases, allowed, label) {
    family <- toupper(as.character(value)[1L])
    if (family %in% names(aliases)) family <- aliases[[family]]
    if (length(family) != 1L || is.na(family) || !family %in% allowed) {
      stop("unknown ", label, " structure.")
    }
    family
  }
  normalize_sharing <- function(value, label) {
    sharing <- if (is.null(value)) "SHARED" else
      toupper(as.character(value)[1L])
    if (length(sharing) != 1L ||
        is.na(sharing) ||
        !sharing %in% c("SHARED", "SEPARATE")) {
      stop(label, " sharing must be \"SHARED\" or \"SEPARATE\".")
    }
    sharing
  }
  regime_config <- function(config, regime, sharing, family, label) {
    nested <- config[[regime]]
    if (sharing == "SHARED" && !is.null(nested)) {
      stop(label, "$", regime, " is only valid with sharing = \"SEPARATE\".")
    }
    if (!is.null(nested) && !is.list(nested)) {
      stop(label, "$", regime, " must be a list.")
    }
    if (!is.null(nested$family)) {
      nested_family <- toupper(as.character(nested$family)[1L])
      if (nested_family != family) {
        stop(label, " family must be the same in finite and LTS regimes.")
      }
    }
    base <- config[setdiff(
      names(config),
      c("sharing", "finite", "lts")
    )]
    nested <- if (is.null(nested)) list() else nested
    nested$family <- NULL
    utils::modifyList(base, nested)
  }
  if (!is.list(omega) || is.null(omega$family)) {
    stop("omega must be a list with a covariance family.")
  }
  omega_family <- normalize_family(
    omega$family,
    c(RR = "RR_DIAG", RRDIAG = "RR_DIAG"),
    c("IND", "HCS", "RR_DIAG", "UN", "BLOCK_DIAG", "BLOCK_HCS"),
    "random-effect covariance"
  )
  omega_sharing <- normalize_sharing(
    omega$sharing,
    "random-effect covariance"
  )
  if (omega_family %in% c("BLOCK_DIAG", "BLOCK_HCS") &&
      random != "RIS") {
    stop(omega_family, " requires random = \"RIS\".")
  }
  omega_finite_config <- regime_config(
    omega,
    "finite",
    omega_sharing,
    omega_family,
    "omega"
  )
  omega_lts_config <- if (omega_sharing == "SHARED") {
    omega_finite_config
  } else {
    regime_config(
      omega,
      "lts",
      omega_sharing,
      omega_family,
      "omega"
    )
  }
  if (!is.null(omega$lts$trend)) {
    stop("the aggregate LTS covariance cannot have its own trend.")
  }
  finite_u <- unlist(lapply(support$nodes, `[[`, "u"), use.names = FALSE)
  parse_trend <- function(trend, label, n_slope) {
    if (is.null(trend)) return(NULL)
    if (!is.list(trend)) stop(label, " trend must be a list.")
    spread <- if (length(finite_u)) diff(range(finite_u)) else 0
    if (!is.finite(spread) || spread <= sqrt(.Machine$double.eps)) {
      stop(label, " trend requires at least two distinct finite support times.")
    }
    slope <- if (is.null(trend$slope)) rep(0, n_slope) else
      as.numeric(trend$slope)
    if (length(slope) == 1L && n_slope > 1L) {
      slope <- rep(slope, n_slope)
    }
    if (length(slope) != n_slope || any(!is.finite(slope))) {
      stop(
        label,
        " trend slope must contain ",
        n_slope,
        " finite value(s)."
      )
    }
    raw_time_limit <- if (lts) 600 / max(abs(c(finite_u, tau))) else
      600 / max(abs(basis_boundary))
    if (any(abs(slope) > raw_time_limit)) {
      stop(label, " trend slope would overflow on the original Ttilde scale.")
    }
    if (any(c("center", "scale") %in% names(trend)))
      stop(label, " trend uses original Ttilde; omit center and scale.")
    list(slope = slope, limit = raw_time_limit,
         boundary = abs(slope) >= raw_time_limit * (1 - 1e-6))
  }
  omega_trend_start <- parse_trend(
    omega_finite_config$trend,
    "omega",
    K
  )
  if (!is.null(omega_trend_start)) {
    omega_trend_start$block_size <- q %/% K
  }
  tail_covariance_u <- if (is.null(omega_trend_start)) NULL else tau
  if (!is.list(residual) || is.null(residual$family)) {
    stop("residual must be a list with a residual family.")
  }
  residual_family <- normalize_family(
    residual$family,
    c(
      DIAG = "MARKER_DIAG",
      MARKER = "MARKER_DIAG",
      MARKER_SPECIFIC = "MARKER_DIAG",
      HOMOSCEDASTIC = "COMMON"
    ),
    c("COMMON", "MARKER_DIAG"),
    "residual variance"
  )
  residual_sharing <- normalize_sharing(
    residual$sharing,
    "residual variance"
  )
  if (!lts && (omega_sharing != "SHARED" || residual_sharing != "SHARED"))
    stop("separate regime covariance is unavailable without LTS.", call. = FALSE)
  residual_finite_config <- regime_config(
    residual,
    "finite",
    residual_sharing,
    residual_family,
    "residual"
  )
  residual_lts_config <- if (residual_sharing == "SHARED") {
    residual_finite_config
  } else {
    regime_config(
      residual,
      "lts",
      residual_sharing,
      residual_family,
      "residual"
    )
  }
  if (!is.null(residual$lts$trend)) {
    stop("the aggregate LTS residual variance cannot have its own trend.")
  }
  nr <- if (residual_family == "COMMON") 1L else K
  residual_trend_start <- parse_trend(
    residual_finite_config$trend,
    "residual",
    nr
  )
  tail_residual_u <- if (is.null(residual_trend_start)) NULL else tau

  initial_omega <- function(config) {
    spec <- config
    spec$family <- omega_family
    spec$trend <- NULL
    if (omega_family == "IND") {
      if (is.null(spec$sd)) spec$sd <- rep(0.7, q)
    } else if (omega_family == "HCS") {
      if (is.null(spec$sd)) spec$sd <- rep(0.7, q)
      if (is.null(spec$rho)) spec$rho <- if (q > 1L) 0.2 else 0
    } else if (omega_family == "RR_DIAG") {
      rank <- if (is.null(spec$rank)) {
        if (is.null(spec$loadings)) 1L else ncol(spec$loadings)
      } else {
        as.integer(spec$rank)
      }
      if (length(rank) != 1L || !is.finite(rank) ||
          rank < 1L || rank > q) {
        stop("RR_DIAG rank must be an integer from 1 through q.")
      }
      if (is.null(spec$loadings)) {
        spec$loadings <- matrix(0, q, rank)
        spec$loadings[cbind(seq_len(rank), seq_len(rank))] <- 0.2
      }
      if (!identical(dim(spec$loadings), c(q, rank))) {
        stop("RR_DIAG loadings must be q by rank.")
      }
      if (is.null(spec$uniqueness_sd)) {
        spec$uniqueness_sd <- rep(sqrt(0.7^2 - 0.2^2), q)
      }
      spec$rank <- rank
    } else if (omega_family == "UN") {
      if (is.null(spec$chol)) spec$chol <- diag(0.7, q, q)
    } else {
      if (is.null(spec$block_chol)) {
        spec$block_chol <- replicate(
          K,
          diag(c(0.7, 0.2), 2L, 2L),
          simplify = FALSE
        )
      }
      if (omega_family == "BLOCK_HCS" && is.null(spec$rho_marker)) {
        spec$rho_marker <- if (K > 1L) 0.2 else
          stop("BLOCK_HCS requires at least two markers.")
      }
    }
    built <- sbjm_Omega(spec)
    if (!identical(dim(built), c(q, q))) {
      stop("omega specification dimension does not match random design.")
    }
    spec
  }

  initial_residual <- function(config) {
    nr <- if (residual_family == "COMMON") 1L else K
    variance <- config$variance
    if (is.null(variance)) variance <- rep(0.5, nr)
    variance <- as.numeric(variance)
    if (length(variance) == 1L && nr > 1L) variance <- rep(variance, nr)
    if (length(variance) != nr || any(!is.finite(variance)) ||
        any(variance <= 0)) {
      stop("residual variance has the wrong length or is not positive.")
    }
    list(family = residual_family, variance = variance)
  }

  omega_start <- initial_omega(omega_finite_config)
  omega_lts_start <- if (omega_sharing == "SHARED") {
    omega_start
  } else {
    initial_omega(omega_lts_config)
  }
  if (omega_family == "RR_DIAG" &&
      omega_lts_start$rank != omega_start$rank) {
    stop("RR_DIAG rank must be the same in finite and LTS regimes.")
  }
  residual_start <- initial_residual(residual_finite_config)
  residual_lts_start <- if (residual_sharing == "SHARED") {
    residual_start
  } else {
    initial_residual(residual_lts_config)
  }
  Omega_start <- sbjm_Omega(omega_start)
  Omega_lts_start <- sbjm_Omega(omega_lts_start)

  random_design <- function(sd) {
    n <- length(sd$y)
    Z <- matrix(0, n, q)
    if (random == "RI") {
      Z[cbind(seq_len(n), sd$mk)] <- 1
    } else {
      Z[cbind(seq_len(n), 2L * sd$mk - 1L)] <- 1
      Z[cbind(seq_len(n), 2L * sd$mk)] <- sd$t
    }
    Z
  }

  residual_covariance <- function(spec, sd, u, regime, trend = NULL) {
    variance <- spec$variance
    if (!is.null(trend)) {
      variance <- variance * exp(trend$slope * u)
    }
    if (spec$family == "COMMON") {
      rep(variance[1L], length(sd$y))
    } else {
      variance[sd$mk]
    }
  }

  component_covariance <- function(z, sd, u, regime) {
    is_lts <- identical(regime, "tail")
    omega_spec <- if (is_lts && omega_sharing == "SEPARATE") {
      z$omega_lts
    } else {
      z$omega
    }
    residual_spec <- if (is_lts && residual_sharing == "SEPARATE") {
      z$residual_lts
    } else {
      z$residual
    }
    omega_trend <- if (is_lts && omega_sharing == "SEPARATE") NULL else
      z$omega_trend
    residual_trend <- if (is_lts && residual_sharing == "SEPARATE") {
      NULL
    } else {
      z$residual_trend
    }
    omega_u <- if (is_lts && !is.null(omega_trend)) {
      tail_covariance_u
    } else {
      u
    }
    residual_u <- if (is_lts && !is.null(residual_trend)) {
      tail_residual_u
    } else {
      u
    }
    Omega <- sbjm_Omega(omega_spec, u = omega_u, trend = omega_trend)
    cO <- chol(Omega)
    list(
      Omega = Omega,
      Oinv = chol2inv(cO),
      logdetO = 2 * sum(log(diag(cO))),
      R = residual_covariance(
        residual_spec,
        sd,
        residual_u,
        regime,
        residual_trend
      )
    )
  }

  covariance_start <- list(
    omega = omega_start,
    omega_lts = omega_lts_start,
    residual = residual_start,
    residual_lts = residual_lts_start,
    omega_trend = omega_trend_start,
    residual_trend = residual_trend_start
  )

  if (is.null(basis_boundary)) {
    basis_boundary <- range(finite_u)
  } else {
    basis_boundary <- as.numeric(basis_boundary)
    if (length(basis_boundary) != 2L || any(!is.finite(basis_boundary)) ||
        basis_boundary[1L] >= basis_boundary[2L] ||
        (basis_extension == "clamp" &&
         (basis_boundary[1L] > min(finite_u) ||
          basis_boundary[2L] < max(finite_u)))) {
      stop("basis_boundary must be a finite increasing interval containing ",
           "all finite support times.", call. = FALSE)
    }
  }
  Bfun <- sbjm_basis_maker(basis_boundary, df, extension = basis_extension)
  S1 <- sbjm_penalty(df, 2L)
  n_functions <- 2L * K + p * K
  nD <- n_functions * df
  nE <- if (lts) n_functions else 0L
  P <- nD + nE
  if (!is.null(mean_map)) {
    mean_map <- as.matrix(mean_map)
    if (!is.numeric(mean_map) || nrow(mean_map) != P ||
        ncol(mean_map) < 1L || any(!is.finite(mean_map)) ||
        qr(mean_map)$rank != ncol(mean_map)) {
      stop("mean_map must be a finite, full-column-rank P-row matrix.",
           call. = FALSE)
    }
  } else if (mean_constraint == "constant_shared") {
    mean_map <- matrix(0, P, n_functions)
    for (j in seq_len(n_functions)) {
      mean_map[(j - 1L) * df + seq_len(df), j] <- 1
      if (lts) mean_map[nD + j, j] <- 1
    }
  } else {
    mean_map <- diag(P)
  }
  if (is.null(theta_start)) {
    theta_start <- numeric(P)
  } else {
    theta_start <- as.numeric(theta_start)
    if (length(theta_start) != P || any(!is.finite(theta_start))) {
      stop("theta_start must contain one finite value per mean coefficient.",
           call. = FALSE)
    }
    if (ncol(mean_map) < P) {
      theta_start <- drop(mean_map %*%
        .sbjm_solve_diagnostic(crossprod(mean_map),
                               crossprod(mean_map, theta_start))$value)
    }
  }
  roles <- c("intercept", "time", "baseline")
  groups <- .sbjm_smoothing_groups(markers, smoothing_scope)
  lam <- .sbjm_normalize_lambda(
    lambda, markers, smoothing_scope, smoothing
  )
  smoothing_group <- function(role, marker) {
    if (smoothing_scope == "pooled") role else
      paste(role, markers[[marker]], sep = "::")
  }

  blocks <- list()
  for (m in seq_len(K)) {
    blocks[[length(blocks) + 1L]] <- list(
      role = "intercept",
      group = smoothing_group("intercept", m),
      idx = (m - 1L) * df + seq_len(df)
    )
  }
  for (m in seq_len(K)) {
    blocks[[length(blocks) + 1L]] <- list(
      role = "time",
      group = smoothing_group("time", m),
      idx = K * df + (m - 1L) * df + seq_len(df)
    )
  }
  for (r in seq_len(p)) {
    for (m in seq_len(K)) {
      blocks[[length(blocks) + 1L]] <- list(
        role = "baseline",
        group = smoothing_group("baseline", m),
        idx = 2L * K * df +
          ((r - 1L) * K + m - 1L) * df +
          seq_len(df)
      )
    }
  }

  eg <- eigen(S1, symmetric = TRUE)
  cut <- 1e-10 * max(1, max(eg$values))
  ip <- which(eg$values > cut)
  iz <- which(eg$values <= cut)
  Tb <- cbind(
    eg$vectors[, iz, drop = FALSE],
    sweep(
      eg$vectors[, ip, drop = FALSE],
      2L,
      sqrt(eg$values[ip]),
      "/"
    )
  )
  Tmat <- diag(nD)
  for (j in seq_along(blocks)) {
    Tmat[blocks[[j]]$idx, blocks[[j]]$idx] <- Tb
    blocks[[j]]$rank <- length(ip)
    blocks[[j]]$pen <- blocks[[j]]$idx[
      length(iz) + seq_along(ip)
    ]
  }
  rank_group <- setNames(
    vapply(
      groups,
      function(g) {
        sum(vapply(
          blocks,
          function(b) if (b$group == g) b$rank else 0L,
          integer(1)
        ))
      },
      integer(1)
    ),
    groups
  )

  A <- Bf <- Zlist <- vector("list", length(sdat))
  for (i in seq_along(sdat)) {
    sd <- sdat[[i]]
    if (is.null(sd)) next
    Zlist[[i]] <- random_design(sd)
    A[[i]] <- sbjm_X_tail(sd, K, p)
    Bf[[i]] <- lapply(
      support$nodes[[i]]$u,
      function(u) as.numeric(Bfun(u))
    )
  }

  Lambda <- function(lam, full = TRUE) {
    L <- matrix(0, if (full) P else nD, if (full) P else nD)
    for (b in blocks) {
      L[b$idx, b$idx] <-
        L[b$idx, b$idx] + lam[[b$group]] * S1
    }
    L
  }

  rho_to_eta <- function(rho, lower) {
    probability <- (rho - lower) / (1 - lower)
    qlogis(pmin(1 - 1e-8, pmax(1e-8, probability)))
  }

  eta_to_rho <- function(eta, lower) {
    lower + (1 - lower) * plogis(eta)
  }

  identify_loadings <- function(loadings) {
    rank <- ncol(loadings)
    rotation <- tryCatch(
      qr.Q(qr(t(loadings[seq_len(rank), , drop = FALSE]))),
      error = function(error) NULL
    )
    if (!is.null(rotation)) loadings <- loadings %*% rotation
    for (j in seq_len(rank)) {
      if (loadings[j, j] < 0) loadings[, j] <- -loadings[, j]
      if (j > 1L) loadings[seq_len(j - 1L), j] <- 0
      loadings[j, j] <- pmax(loadings[j, j], 1e-8)
    }
    loadings
  }

  omega_pack <- function(spec) {
    family <- spec$family
    if (family == "IND") return(log(spec$sd))
    if (family == "HCS") {
      value <- log(spec$sd)
      if (q > 1L) {
        value <- c(
          value,
          rho_to_eta(spec$rho, -1 / (q - 1L))
        )
      }
      return(value)
    }
    if (family == "RR_DIAG") {
      loadings <- identify_loadings(spec$loadings)
      rank <- ncol(loadings)
      index <- do.call(
        rbind,
        lapply(
          seq_len(rank),
          function(j) cbind(row = j:q, column = j)
        )
      )
      value <- loadings[index]
      diagonal <- index[, "row"] == index[, "column"]
      value[diagonal] <- log(value[diagonal])
      return(c(value, log(spec$uniqueness_sd)))
    }
    if (family == "UN") {
      index <- which(
        lower.tri(spec$chol, diag = TRUE),
        arr.ind = TRUE
      )
      value <- spec$chol[index]
      diagonal <- index[, 1L] == index[, 2L]
      value[diagonal] <- log(value[diagonal])
      return(value)
    }
    value <- unlist(
      lapply(
        spec$block_chol,
        function(L) {
          c(log(L[1L, 1L]), L[2L, 1L], log(L[2L, 2L]))
        }
      ),
      use.names = FALSE
    )
    if (family == "BLOCK_HCS") {
      value <- c(
        value,
        rho_to_eta(spec$rho_marker, -1 / (K - 1L))
      )
    }
    value
  }

  omega_unpack <- function(eta, template) {
    family <- template$family
    if (family == "IND") {
      return(list(family = family, sd = exp(eta[seq_len(q)])))
    }
    if (family == "HCS") {
      rho <- if (q > 1L) {
        eta_to_rho(eta[q + 1L], -1 / (q - 1L))
      } else {
        0
      }
      return(list(
        family = family,
        sd = exp(eta[seq_len(q)]),
        rho = rho
      ))
    }
    if (family == "RR_DIAG") {
      rank <- as.integer(template$rank)
      index <- do.call(
        rbind,
        lapply(
          seq_len(rank),
          function(j) cbind(row = j:q, column = j)
        )
      )
      nl <- nrow(index)
      value <- eta[seq_len(nl)]
      diagonal <- index[, "row"] == index[, "column"]
      value[diagonal] <- exp(value[diagonal])
      loadings <- matrix(0, q, rank)
      loadings[index] <- value
      list(
        family = family,
        rank = rank,
        loadings = loadings,
        uniqueness_sd = exp(eta[nl + seq_len(q)])
      )
    } else if (family == "UN") {
      index <- which(
        lower.tri(matrix(0, q, q), diag = TRUE),
        arr.ind = TRUE
      )
      value <- eta[seq_len(nrow(index))]
      diagonal <- index[, 1L] == index[, 2L]
      value[diagonal] <- exp(value[diagonal])
      chol_factor <- matrix(0, q, q)
      chol_factor[index] <- value
      list(family = family, chol = chol_factor)
    } else {
      block_chol <- lapply(seq_len(K), function(m) {
        value <- eta[3L * m + c(-2L, -1L, 0L)]
        matrix(
          c(exp(value[1L]), 0, value[2L], exp(value[3L])),
          2L,
          2L,
          byrow = TRUE
        )
      })
      spec <- list(family = family, block_chol = block_chol)
      if (family == "BLOCK_HCS") {
        spec$rho_marker <- eta_to_rho(
          eta[3L * K + 1L],
          -1 / (K - 1L)
        )
      }
      spec
    }
  }

  parvec <- function(z) {
    value <- c(
      z$theta,
      omega_pack(z$omega),
      log(z$residual$variance)
    )
    if (omega_sharing == "SEPARATE") {
      value <- c(value, omega_pack(z$omega_lts))
    }
    if (residual_sharing == "SEPARATE") {
      value <- c(value, log(z$residual_lts$variance))
    }
    if (!is.null(z$omega_trend)) value <- c(value, z$omega_trend$slope)
    if (!is.null(z$residual_trend)) {
      value <- c(value, z$residual_trend$slope)
    }
    value
  }

  gaussian_piece <- function(z, sd, Z, r, u, regime) {
    covariance <- component_covariance(z, sd, u, regime)
    cpp_sbjm_gaussian_kernel(
      r, Z, covariance$R, covariance$Oinv, covariance$logdetO,
      return_rinv = FALSE
    )
  }

  regularize_covariance <- function(value) {
    value <- (value + t(value)) / 2
    scale <- max(1, mean(abs(diag(value))))
    floor <- 1e-8 * scale
    above_floor <- value
    diag(above_floor) <- diag(above_floor) - floor
    if (!is.null(tryCatch(
      chol(above_floor),
      error = function(error) NULL
    ))) {
      return(value)
    }
    eigenvalue <- eigen(
      value,
      symmetric = TRUE,
      only.values = TRUE
    )$values
    if (min(eigenvalue) < floor) {
      diag(value) <- diag(value) + floor - min(eigenvalue)
    }
    value
  }

  hcs_update <- function(Mb, current) {
    if (q == 1L) {
      return(list(
        family = "HCS",
        sd = sqrt(pmax(Mb[1L, 1L], 1e-8)),
        rho = 0
      ))
    }
    lower <- -1 / (q - 1L)
    coord <- function(s, r) {
      c(
        log(s),
        qlogis(
          (
            pmin(1 - 1e-6, pmax(lower + 1e-6, r)) -
              lower
          ) / (1 - lower)
        )
      )
    }
    unpack <- function(a) {
      pr <- plogis(a[q + 1L])
      list(
        s = exp(a[seq_len(q)]),
        r = lower + (1 - lower) * pr,
        dr = (1 - lower) * pr * (1 - pr)
      )
    }
    fg <- function(a) {
      u <- unpack(a)
      O <- sbjm_Omega(list(
        family = "HCS",
        sd = u$s,
        rho = u$r
      ))
      ch <- tryCatch(chol(O), error = function(error) NULL)
      if (is.null(ch)) {
        return(list(
          value = Inf,
          gradient = rep(0, q + 1L)
        ))
      }
      inv <- chol2inv(ch)
      value <- 0.5 * (
        2 * sum(log(diag(ch))) +
          sum(inv * t(Mb))
      )
      G <- 0.5 * (inv - inv %*% Mb %*% inv)
      dR <- u$s %o% u$s
      diag(dR) <- 0
      list(
        value = value,
        gradient = c(
          2 * rowSums(G * O),
          sum(G * dR) * u$dr
        )
      )
    }
    sd0 <- sqrt(pmax(diag(Mb), 1e-8))
    R0 <- Mb / (sd0 %o% sd0)
    projected <- coord(sd0, mean(R0[lower.tri(R0)]))
    present <- coord(current$sd, current$rho)
    start <- if (fg(present)$value < fg(projected)$value) {
      present
    } else {
      projected
    }
    op <- optim(
      start,
      function(a) fg(a)$value,
      function(a) fg(a)$gradient,
      method = "L-BFGS-B",
      lower = rep(-20, q + 1L),
      upper = rep(20, q + 1L),
      control = list(maxit = 60L)
    )
    value <- unpack(if (is.finite(op$value)) op$par else start)
    list(family = "HCS", sd = value$s, rho = value$r)
  }

  omega_objective <- function(eta, Mb, template) {
    spec <- omega_unpack(eta, template)
    Omega <- tryCatch(
      sbjm_Omega(spec),
      error = function(error) NULL
    )
    if (is.null(Omega)) return(Inf)
    cO <- tryCatch(
      chol(Omega),
      error = function(error) NULL
    )
    if (is.null(cO)) return(Inf)
    Oinv <- chol2inv(cO)
    0.5 * (
      2 * sum(log(diag(cO))) +
        sum(Oinv * t(Mb))
    )
  }

  omega_update <- function(Mb, current) {
    Mb <- regularize_covariance(Mb)
    family <- current$family
    if (family == "IND") {
      return(list(family = family, sd = sqrt(diag(Mb))))
    }
    if (family == "HCS") return(hcs_update(Mb, current))
    if (family == "UN") {
      return(list(family = family, chol = t(chol(Mb))))
    }
    if (family == "BLOCK_DIAG") {
      block_chol <- lapply(seq_len(K), function(m) {
        index <- 2L * m + c(-1L, 0L)
        t(chol(regularize_covariance(
          Mb[index, index, drop = FALSE]
        )))
      })
      return(list(family = family, block_chol = block_chol))
    }

    candidate <- current
    if (family == "RR_DIAG") {
      rank <- as.integer(current$rank)
      decomposition <- eigen(Mb, symmetric = TRUE)
      loading_scale <- sqrt(pmax(
        decomposition$values[seq_len(rank)] * 0.5,
        1e-8
      ))
      loadings <- sweep(
        decomposition$vectors[, seq_len(rank), drop = FALSE],
        2L,
        loading_scale,
        "*"
      )
      loadings <- identify_loadings(loadings)
      uniqueness_var <- pmax(
        diag(Mb - tcrossprod(loadings)),
        1e-8
      )
      candidate <- list(
        family = family,
        rank = rank,
        loadings = loadings,
        uniqueness_sd = sqrt(uniqueness_var)
      )
    } else if (family == "BLOCK_HCS") {
      block_chol <- lapply(seq_len(K), function(m) {
        index <- 2L * m + c(-1L, 0L)
        t(chol(regularize_covariance(
          Mb[index, index, drop = FALSE]
        )))
      })
      Lblock <- matrix(0, q, q)
      for (m in seq_len(K)) {
        index <- 2L * m + c(-1L, 0L)
        Lblock[index, index] <- block_chol[[m]]
      }
      standardized <-
        solve(Lblock) %*% Mb %*% t(solve(Lblock))
      cross_value <- numeric(0)
      for (m1 in seq_len(K - 1L)) {
        for (m2 in (m1 + 1L):K) {
          i1 <- 2L * m1 + c(-1L, 0L)
          i2 <- 2L * m2 + c(-1L, 0L)
          cross_value <- c(
            cross_value,
            diag(standardized[i1, i2, drop = FALSE])
          )
        }
      }
      lower <- -1 / (K - 1L)
      candidate <- list(
        family = family,
        block_chol = block_chol,
        rho_marker = pmin(
          1 - 1e-6,
          pmax(lower + 1e-6, mean(cross_value))
        )
      )
    }

    present_eta <- omega_pack(current)
    candidate_eta <- omega_pack(candidate)
    present_value <- omega_objective(
      present_eta,
      Mb,
      current
    )
    candidate_value <- omega_objective(
      candidate_eta,
      Mb,
      current
    )
    start <- if (present_value <= candidate_value) {
      present_eta
    } else {
      candidate_eta
    }
    op <- optim(
      start,
      omega_objective,
      Mb = Mb,
      template = current,
      method = "L-BFGS-B",
      lower = rep(-20, length(start)),
      upper = rep(20, length(start)),
      control = list(maxit = 80L)
    )
    omega_unpack(
      if (is.finite(op$value)) op$par else start,
      current
    )
  }

  trend_update <- function(components, current, trend) {
    if (!length(components)) return(list(omega = current, trend = trend))
    w <- vapply(components, `[[`, numeric(1), "weight")
    x <- vapply(components, `[[`, numeric(1), "index")
    S <- matrix(vapply(
      components,
      function(value) as.numeric(value$second),
      numeric(q * q)
    ), nrow = q * q)
    sw <- sum(w)
    time_scale <- max(abs(x))
    block_size <- q %/% K
    pair_rate <- function(slope) {
      coordinate <- rep(as.numeric(slope), each = block_size)
      as.numeric(outer(coordinate, coordinate, "+") / 2)
    }
    moment <- function(slope) {
      adjusted <- S * exp(-pair_rate(slope) %o% x)
      matrix(adjusted %*% w / sw, q, q)
    }
    objective <- function(spec, slope) {
      O <- sbjm_Omega(spec)
      cO <- chol(O)
      inv <- chol2inv(cO)
      weighted_second <- sweep(S, 1L, as.numeric(t(inv)), "*")
      trace <- colSums(weighted_second * exp(-pair_rate(slope) %o% x))
      0.5 * (sw * 2 * sum(log(diag(cO))) +
        sum(w * (block_size * sum(slope) * x + trace)))
    }
    slope <- as.numeric(trend$slope)
    value <- objective(current, slope)
    if (sum(w * (x - sum(w * x) / sw)^2) /
        (sw * time_scale^2) < 1e-8) {
      zero <- numeric(K)
      proposed <- omega_update(moment(zero), current)
      proposed_value <- objective(proposed, zero)
      if (is.finite(proposed_value) && proposed_value <= value + 1e-8) {
        current <- proposed
        slope <- zero
      }
    } else for (iteration in seq_len(30L)) {
      target <- moment(slope)
      proposed <- omega_update(target, current)
      proposed_value <- objective(proposed, slope)
      if (is.finite(proposed_value) && proposed_value <= value + 1e-8) {
        current <- proposed
        value <- proposed_value
      }
      cO <- chol(sbjm_Omega(current))
      slope_objective <- .sbjm_trend_objective(
        S, w, x, chol2inv(cO), 2 * sum(log(diag(cO))), K
      )
      optimized <- optim(
        slope,
        slope_objective$fn,
        gr = slope_objective$gr,
        method = "L-BFGS-B",
        lower = rep(-trend$limit, K),
        upper = rep(trend$limit, K),
        control = list(maxit = 80L,
                       parscale = rep(1 / time_scale, K))
      )
      proposed_slope <- optimized$par
      proposed_value <- objective(current, proposed_slope)
      if (!is.finite(proposed_value) || proposed_value > value + 1e-8) break
      change <- max(abs(proposed_slope - slope)) * time_scale
      slope <- proposed_slope
      value <- proposed_value
      if (change < tol) break
    }
    trend$slope <- slope
    trend$boundary <- abs(slope) >= trend$limit * (1 - 1e-6)
    list(omega = current, trend = trend)
  }

  residual_trend_update <- function(components, current, trend) {
    if (!length(components)) {
      return(list(residual = current, trend = trend))
    }
    w <- vapply(components, `[[`, numeric(1), "weight")
    x <- vapply(components, `[[`, numeric(1), "index")
    slope <- as.numeric(trend$slope)
    variance <- current$variance
    numerator <- matrix(vapply(
      components,
      function(value) value$numerator,
      numeric(length(variance))
    ), nrow = length(variance))
    denominator <- matrix(vapply(
      components,
      function(value) value$denominator,
      numeric(length(variance))
    ), nrow = length(variance))
    for (j in seq_along(variance)) {
      numerator_j <- numerator[j, ]
      denominator_j <- denominator[j, ]
      usable <- is.finite(w) & w > 0 & is.finite(x) &
        is.finite(numerator_j) & is.finite(denominator_j) &
        denominator_j > 0
      if (!any(usable)) next
      ww <- w[usable]
      xx <- x[usable]
      ss <- numerator_j[usable]
      nn <- denominator_j[usable]
      time_scale <- max(abs(xx))
      profile <- function(delta, value_only = TRUE) {
        adjusted <- exp(-delta * xx)
        sigma2 <- pmax(sum(ww * ss * adjusted) / sum(ww * nn), 1e-8)
        value <- 0.5 * sum(ww * (
          nn * (log(sigma2) + delta * xx) +
            ss / (sigma2 * exp(delta * xx))
        ))
        if (value_only) value else c(value = value, variance = sigma2)
      }
      if (sum(ww * (xx - weighted.mean(xx, ww))^2) /
          (sum(ww) * time_scale^2) < 1e-8) {
        candidate <- profile(0, value_only = FALSE)
        slope[j] <- 0
      } else {
        optimum <- optimize(
          function(delta) profile(delta), c(-trend$limit, trend$limit),
          tol = tol / time_scale
        )
        candidate <- profile(optimum$minimum, value_only = FALSE)
        slope[j] <- optimum$minimum
      }
      variance[j] <- candidate["variance"]
    }
    current$variance <- variance
    trend$slope <- slope
    trend$boundary <- abs(slope) >= trend$limit * (1 - 1e-6)
    list(residual = current, trend = trend)
  }

  variance_update <- function(z, es) {
    Mb <- matrix(0, q, q)
    Mb_by_regime <- list(
      finite = matrix(0, q, q),
      lts = matrix(0, q, q)
    )
    sw <- 0
    sw_by_regime <- c(finite = 0, lts = 0)
    nr <- if (residual_family == "COMMON") 1L else K
    num <- den <- numeric(nr)
    num_by_regime <- list(
      finite = numeric(nr),
      lts = numeric(nr)
    )
    den_by_regime <- list(
      finite = numeric(nr),
      lts = numeric(nr)
    )
    n_trend_components <- if (is.null(z$omega_trend) &&
                              is.null(z$residual_trend)) 0L else
      sum(lengths(es$W)) + sum(es$wE > 1e-10)
    omega_trend_components <- if (is.null(z$omega_trend)) list() else
      vector("list", n_trend_components)
    residual_trend_components <- if (is.null(z$residual_trend)) list() else
      vector("list", n_trend_components)
    omega_trend_index <- 0L
    residual_trend_index <- 0L
    theta_finite_matrix <- matrix(
      z$theta[seq_len(nD)],
      nrow = df,
      ncol = n_functions
    )
    theta_tail <- z$theta[nD + seq_len(nE)]
    add <- function(i, mean, w, u, regime) {
      sd <- sdat[[i]]
      Z <- Zlist[[i]]
      r <- drop(sd$y - mean)
      pc <- gaussian_piece(z, sd, Z, r, u, regime)
      key <- if (identical(regime, "finite")) "finite" else "lts"
      second <- pc$C + tcrossprod(pc$m)
      if (!is.null(z$omega_trend)) {
        omega_trend_index <<- omega_trend_index + 1L
        omega_trend_components[[omega_trend_index]] <<- list(
          weight = w,
          index = if (identical(regime, "finite")) {
            u
          } else {
            tail_covariance_u
          },
          second = second,
          regime = key
        )
      }
      Mb <<- Mb + w * second
      Mb_by_regime[[key]] <<- Mb_by_regime[[key]] + w * second
      sw <<- sw + w
      sw_by_regime[key] <<- sw_by_regime[key] + w
      e <- r - drop(Z %*% pc$m)
      v <- rowSums((Z %*% pc$C) * Z)
      expected_square <- e^2 + v
      if (residual_family == "COMMON") {
        contribution_num <- sum(expected_square)
        contribution_den <- length(expected_square)
      } else {
        marker <- factor(sd$mk, levels = seq_len(K))
        contribution_num <- as.numeric(tapply(
          expected_square,
          marker,
          sum,
          default = 0
        ))
        contribution_den <- as.numeric(table(marker))
      }
      if (!is.null(z$residual_trend)) {
        residual_trend_index <<- residual_trend_index + 1L
        residual_trend_components[[residual_trend_index]] <<- list(
          weight = w,
          index = if (identical(regime, "finite")) {
            u
          } else {
            tail_residual_u
          },
          numerator = contribution_num,
          denominator = contribution_den,
          regime = key
        )
      }
      num <<- num + w * contribution_num
      den <<- den + w * contribution_den
      num_by_regime[[key]] <<-
        num_by_regime[[key]] + w * contribution_num
      den_by_regime[[key]] <<-
        den_by_regime[[key]] + w * contribution_den
    }
    for (i in seq_along(sdat)) {
      sd <- sdat[[i]]
      if (is.null(sd)) next
      for (k in seq_along(es$W[[i]])) {
        if (es$W[[i]][k] > 1e-10) {
          add(
            i,
            A[[i]] %*% drop(crossprod(
              theta_finite_matrix,
              Bf[[i]][[k]]
            )),
            es$W[[i]][k],
            support$nodes[[i]]$u[k],
            "finite"
          )
        }
      }
      if (es$wE[i] > 1e-10) {
        add(
          i,
          A[[i]] %*% theta_tail,
          es$wE[i],
          NA_real_,
          "tail"
        )
      }
    }
    if (omega_trend_index < length(omega_trend_components)) {
      omega_trend_components <- omega_trend_components[
        seq_len(omega_trend_index)
      ]
    }
    if (residual_trend_index < length(residual_trend_components)) {
      residual_trend_components <- residual_trend_components[
        seq_len(residual_trend_index)
      ]
    }
    current_omega_lts <- if (is.null(z$omega_lts)) z$omega else z$omega_lts
    current_residual_lts <- if (is.null(z$residual_lts)) {
      z$residual
    } else {
      z$residual_lts
    }
    update_omega <- function(moment, weight, current) {
      if (!is.finite(weight) || weight <= 1e-10) return(current)
      omega_update(moment / weight, current)
    }
    update_residual <- function(numerator, denominator, current) {
      variance <- current$variance
      estimable <- is.finite(denominator) & denominator > 1e-10
      variance[estimable] <- pmax(
        numerator[estimable] / denominator[estimable],
        1e-8
      )
      list(family = residual_family, variance = variance)
    }
    trend_updated <- z$omega_trend
    if (!is.null(z$omega_trend)) {
      used <- if (omega_sharing == "SHARED") omega_trend_components else
        Filter(
          function(value) value$regime == "finite",
          omega_trend_components
        )
      updated <- trend_update(used, z$omega, z$omega_trend)
      omega_updated <- updated$omega
      trend_updated <- updated$trend
      omega_lts_updated <- if (omega_sharing == "SHARED") {
        omega_updated
      } else {
        update_omega(
          Mb_by_regime$lts,
          sw_by_regime["lts"],
          current_omega_lts
        )
      }
    } else if (omega_sharing == "SHARED") {
      omega_updated <- update_omega(Mb, sw, z$omega)
      omega_lts_updated <- omega_updated
    } else {
      omega_updated <- update_omega(
        Mb_by_regime$finite,
        sw_by_regime["finite"],
        z$omega
      )
      omega_lts_updated <- update_omega(
        Mb_by_regime$lts,
        sw_by_regime["lts"],
        current_omega_lts
      )
    }
    residual_trend_updated <- z$residual_trend
    if (!is.null(z$residual_trend)) {
      used <- if (residual_sharing == "SHARED") {
        residual_trend_components
      } else {
        Filter(
          function(value) value$regime == "finite",
          residual_trend_components
        )
      }
      updated <- residual_trend_update(
        used,
        z$residual,
        z$residual_trend
      )
      residual_updated <- updated$residual
      residual_trend_updated <- updated$trend
      residual_lts_updated <- if (residual_sharing == "SHARED") {
        residual_updated
      } else {
        update_residual(
          num_by_regime$lts,
          den_by_regime$lts,
          current_residual_lts
        )
      }
    } else if (residual_sharing == "SHARED") {
      residual_updated <- update_residual(num, den, z$residual)
      residual_lts_updated <- residual_updated
    } else {
      residual_updated <- update_residual(
        num_by_regime$finite,
        den_by_regime$finite,
        z$residual
      )
      residual_lts_updated <- update_residual(
        num_by_regime$lts,
        den_by_regime$lts,
        current_residual_lts
      )
    }
    result <- list(
      omega = omega_updated,
      omega_lts = omega_lts_updated,
      residual = residual_updated,
      residual_lts = residual_lts_updated
    )
    if (!is.null(z$omega_trend)) result$omega_trend <- trend_updated
    if (!is.null(z$residual_trend)) {
      result$residual_trend <- residual_trend_updated
    }
    result
  }

  engine_configuration <- list(
    K = K, q = q, nD = nD, nE = nE,
    Zlist = Zlist, Bf = Bf, A = A,
    omega_sharing = omega_sharing,
    residual_sharing = residual_sharing,
    residual_family = residual_family,
    tail_covariance_u = tail_covariance_u,
    tail_residual_u = tail_residual_u,
    omega_update = omega_update
  )
  engine <- .sbjm_engine(engine_configuration, sdat, support,
                          backend = "compiled")
  engine_pass <- engine$pass
  trend_pass <- function(z, compute_mean = FALSE,
                         compute_variance = FALSE) {
    out <- engine_pass(z, compute_mean = compute_mean)
    if (compute_variance) {
      out$variance <- variance_update(
        z,
        list(ll = out$ll, W = out$W, wE = out$wE)
      )
    }
    out
  }
  fit_pass <- if (is.null(omega_trend_start) &&
                  is.null(residual_trend_start)) engine_pass else trend_pass
  assemble_normal <- function(pa) {
    A <- matrix(0, P, P)
    A[seq_len(nD), seq_len(nD)] <- pa$Aff
    jj <- nD + seq_len(nE)
    A[jj, jj] <- pa$Aee
    list(A = A, b = c(pa$bf, pa$be))
  }

  fixed_cycle <- function(z, lam, cycle) {
    L <- Lambda(lam)
    pa <- fit_pass(z, compute_mean = TRUE)
    previous <- -Inf
    old <- parvec(z)
    pchange <- Inf
    trace <- NULL
    converged <- FALSE
    for (it in seq_len(maxit)) {
      objective <- pa$ll -
        0.5 * drop(crossprod(z$theta, L %*% z$theta))
      rel <- abs(objective - previous) / max(1, abs(objective))
      trace <- rbind(
        trace,
        data.frame(
          cycle = cycle,
          iteration = it,
          observed = pa$ll,
          penalized = objective,
          relative_objective = rel,
          relative_parameter = pchange,
          solve_method = NA_character_,
          solve_rcond = NA_real_,
          solve_relative_ridge = NA_real_
        )
      )
      if (it > 1L && rel < tol && pchange < tol) {
        converged <- TRUE
        break
      }
      previous <- objective
      nm <- assemble_normal(pa)
      nextz <- z
      solved <- .sbjm_solve_diagnostic(
        crossprod(mean_map, (nm$A + L) %*% mean_map),
        drop(crossprod(mean_map, nm$b))
      )
      nextz$theta <- drop(mean_map %*% solved$value)
      trace[nrow(trace), c("solve_method", "solve_rcond",
                           "solve_relative_ridge")] <-
        list(solved$method, solved$rcond, solved$relative_ridge)
      meanz <- nextz
      pv <- fit_pass(nextz, compute_variance = TRUE)
      vu <- if (is.null(nextz$omega_trend) &&
                is.null(nextz$residual_trend)) {
        .sbjm_covariance_update(nextz, pv, engine_configuration)
      } else {
        pv$variance
      }
      nextz$omega <- vu$omega
      nextz$omega_lts <- vu$omega_lts
      nextz$residual <- vu$residual
      nextz$residual_lts <- vu$residual_lts
      if (!is.null(vu$omega_trend)) nextz$omega_trend <- vu$omega_trend
      if (!is.null(vu$residual_trend)) {
        nextz$residual_trend <- vu$residual_trend
      }
      next_pass <- fit_pass(nextz, compute_mean = TRUE)
      if ((!is.null(nextz$omega_trend) ||
           !is.null(nextz$residual_trend)) &&
          next_pass$ll < pv$ll - 1e-8) {
        nextz <- meanz
        next_pass <- fit_pass(nextz, compute_mean = TRUE)
      }
      nv <- parvec(nextz)
      pchange <- max(abs(nv - old) / (1 + abs(old)))
      old <- nv
      z <- nextz
      pa <- next_pass
    }
    nm <- assemble_normal(pa)
    list(
      par = z,
      estep = list(W = pa$W, wE = pa$wE, ll = pa$ll),
      Fm = nm$A[seq_len(nD), seq_len(nD)],
      vm = nm$b[seq_len(nD)],
      converged = converged,
      trace = trace
    )
  }

  working_state <- function(Fm, vm, lam,
                            Ft = crossprod(Tmat, Fm %*% Tmat),
                            vt = drop(crossprod(Tmat, vm))) {
    pd <- numeric(nD)
    for (b in blocks) {
      pd[b$pen] <- lam[[b$group]]
    }
    H <- (Ft + t(Ft)) / 2 + diag(pd, nD)
    hfs_scale <- max(1, mean(abs(diag(H))))
    jitter <- 1e-8
    ch <- NULL
    for (j in seq_len(24L)) {
      ch <- tryCatch(
        chol(H + diag(jitter, nD)),
        error = function(error) NULL
      )
      if (!is.null(ch)) break
      jitter <- 2 * jitter
    }
    if (is.null(ch)) {
      return(list(ok = FALSE, value = -Inf,
                  relative_jitter = jitter / hfs_scale,
                  excessive_jitter = TRUE))
    }
    Hi <- chol2inv(ch)
    a <- drop(Hi %*% vt)
    ee <- qq <- setNames(numeric(length(groups)), groups)
    for (b in blocks) {
      ee[b$group] <- ee[b$group] +
        max(0, b$rank - lam[[b$group]] * sum(diag(Hi)[b$pen]))
      qq[b$group] <- qq[b$group] + sum(a[b$pen]^2)
    }
    score <- ee - unlist(lam[groups]) * qq
    scaled <- score / (1 + ee + unlist(lam[groups]) * qq)
    lo <- unlist(lam[groups]) <=
      1e-6 * (1 + sqrt(.Machine$double.eps))
    hi <- unlist(lam[groups]) >=
      1e8 * (1 - sqrt(.Machine$double.eps))
    kkt <- (lo & score <= 0) | (hi & score >= 0)
    projected <- scaled
    projected[kkt] <- 0
    boundary <- (ee <= 1e-2 & abs(scaled) <= 1e-4) | kkt
    value <- 0.5 * sum(vt * a) - sum(log(diag(ch))) +
      0.5 * sum(rank_group * log(unlist(lam[groups])))
    list(
      ok = is.finite(value),
      value = value,
      theta = drop(Tmat %*% a),
      edf = ee,
      roughness = qq,
      projected = projected,
      boundary = boundary,
      jitter = jitter,
      relative_jitter = jitter / hfs_scale,
      excessive_jitter = jitter / hfs_scale > 1e-6
    )
  }

  frozen_hfs <- function(Fm, vm, start) {
    Ft <- crossprod(Tmat, Fm %*% Tmat)
    vt <- drop(crossprod(Tmat, vm))
    current <- start
    trace <- NULL
    converged <- FALSE
    for (it in seq_len(120L)) {
      before <- working_state(Fm, vm, current, Ft, vt)
      if (!before$ok) break
      prop <- current
      for (g in groups) {
        if (!before$boundary[g]) {
          raw <- if (before$roughness[g] <= .Machine$double.eps) {
            if (before$edf[g] <= .Machine$double.eps) current[g] else 1e8
          } else {
            before$edf[g] / before$roughness[g]
          }
          prop[g] <- pmin(1e8, pmax(1e-6, raw))
        }
      }
      oldrho <- log(current)
      target <- log(prop)
      accepted <- FALSE
      after <- before
      trial <- current
      half <- 0L
      for (half in 0:15) {
        trial <- setNames(
          exp(oldrho + 2^-half * (target - oldrho)),
          groups
        )
        after <- working_state(Fm, vm, trial, Ft, vt)
        if (after$ok && after$value >= before$value) {
          accepted <- max(abs(log(trial / current))) >=
            sqrt(.Machine$double.eps)
          break
        }
      }
      step <- if (accepted) {
        max(abs(log(trial / current)))
      } else {
        max(abs(log(prop / current)))
      }
      gain <- abs(after$value - before$value) /
        (1 + abs(before$value))
      trace <- rbind(
        trace,
        data.frame(
          iteration = it,
          group = groups,
          old = unlist(current),
          target = unlist(prop),
          accepted = unlist(trial),
          edf = before$edf,
          roughness = before$roughness,
          projected_score = after$projected,
          halving = half
        )
      )
      if (max(abs(after$projected)) < 1e-4 &&
          step < 1e-3 &&
          gain < 1e-6 &&
          (accepted || step < sqrt(.Machine$double.eps))) {
        if (accepted) current <- trial
        converged <- TRUE
        break
      }
      if (!accepted) break
      current <- trial
    }
    list(
      lambda = current,
      changed = max(abs(log(current / start))) >=
        sqrt(.Machine$double.eps),
      converged = converged,
      state = working_state(Fm, vm, current, Ft, vt),
      trace = trace
    )
  }

  z <- list(
    theta = theta_start,
    omega = omega_start,
    omega_lts = omega_lts_start,
    residual = residual_start,
    residual_lts = residual_lts_start,
    omega_trend = omega_trend_start,
    residual_trend = residual_trend_start
  )
  cycles <- list()
  fit <- fixed_cycle(z, lam, 1L)
  cycles[[1L]] <- fit$trace
  attempted_iterations <- .sbjm_fixed_cycle_iterations(fit)
  lambda_converged <- smoothing == "fixed"
  hfs_stop_reason <- if (smoothing == "fixed") {
    "fixed_smoothing"
  } else if (!fit$converged) {
    "initial_fixed_cycle_failed"
  } else {
    "outer_iteration_limit"
  }
  lambda_trace <- NULL
  if (smoothing == "hfs" && fit$converged) {
    for (outer in seq_len(hfs_maxit)) {
      before <- working_state(fit$Fm, fit$vm, lam)
      fr <- frozen_hfs(fit$Fm, fit$vm, lam)
      if (!is.null(fr$trace)) {
        fr$trace$cycle <- outer
        lambda_trace <- rbind(lambda_trace, fr$trace)
      }
      step <- max(abs(log(fr$lambda / lam)))
      gain <- max(
        0,
        (fr$state$value - before$value) / (1 + abs(before$value))
      )
      if (fr$converged &&
          max(abs(before$projected)) < 1e-4 &&
          step < 1e-3 &&
          gain < 1e-6) {
        lambda_converged <- TRUE
        hfs_stop_reason <- "stationary"
        break
      }
      if (!isTRUE(fr$state$ok)) {
        hfs_stop_reason <- "invalid_frozen_state"
        break
      }
      if (!isTRUE(fr$changed)) {
        hfs_stop_reason <- "no_accepted_update"
        break
      }
      if (!is.finite(fr$state$value) || fr$state$value < before$value) {
        hfs_stop_reason <- "frozen_objective_decrease"
        break
      }
      candidate_fit <- fixed_cycle(fit$par, fr$lambda, outer + 1L)
      attempted_iterations <- attempted_iterations +
        .sbjm_fixed_cycle_iterations(candidate_fit)
      transaction <- .sbjm_hfs_transaction(
        fit, lam, candidate_fit, fr$lambda
      )
      if (!transaction$committed) {
        hfs_stop_reason <- "candidate_fixed_cycle_failed"
        break
      }
      fit <- transaction$fit
      lam <- transaction$lambda
      cycles[[length(cycles) + 1L]] <- candidate_fit$trace
    }
  }

  z <- fit$par
  solve_method <- unlist(lapply(cycles, `[[`, "solve_method"),
                           use.names = FALSE)
  solve_rcond <- unlist(lapply(cycles, `[[`, "solve_rcond"),
                          use.names = FALSE)
  solve_ridge <- unlist(lapply(cycles, `[[`, "solve_relative_ridge"),
                          use.names = FALSE)
  final_hfs <- if (smoothing == "hfs") {
    working_state(fit$Fm, fit$vm, lam)
  } else {
    NULL
  }
  trend_boundary <- any(c(
    if (is.null(z$omega_trend)) FALSE else z$omega_trend$boundary,
    if (is.null(z$residual_trend)) FALSE else z$residual_trend$boundary
  ))
  if (verbose) {
    cat(
      "Converged:", fit$converged,
      "HFS:", lambda_converged,
      "lambda:", paste(signif(lam, 8), collapse = "/"),
      "\n"
    )
  }
  Omega <- sbjm_Omega(z$omega)
  Omega_lts <- if (lts) sbjm_Omega(z$omega_lts) else NULL
  Omega_lts_evaluated <- if (!lts) NULL else if (omega_sharing == "SHARED" &&
      !is.null(z$omega_trend)) {
    sbjm_Omega(z$omega, u = tau, trend = z$omega_trend)
  } else {
    Omega_lts
  }
  residual_variance_lts_evaluated <- if (!lts) NULL else if (residual_sharing == "SHARED" &&
      !is.null(z$residual_trend)) {
    z$residual$variance * exp(z$residual_trend$slope * tau)
  } else {
    z$residual_lts$variance
  }
  sb <- sqrt(diag(Omega))
  sb_lts <- if (lts) sqrt(diag(Omega_lts)) else NULL
  rho <- if (z$omega$family == "HCS") z$omega$rho else NA_real_
  rho_lts <- if (!lts) NULL else if (z$omega_lts$family == "HCS") {
    z$omega_lts$rho
  } else {
    NA_real_
  }
  list(
    theta = z$theta,
    sb = sb,
    sb_lts = sb_lts,
    sb_lts_evaluated = if (lts) sqrt(diag(Omega_lts_evaluated)) else NULL,
    rho = rho,
    rho_lts = rho_lts,
    sig2 = z$residual$variance,
    sig2_lts = if (lts) z$residual_lts$variance else NULL,
    residual_variance_lts_evaluated = residual_variance_lts_evaluated,
    random = random,
    q = q,
    omega = z$omega,
    omega_lts = if (lts) z$omega_lts else NULL,
    residual = z$residual,
    residual_lts = if (lts) z$residual_lts else NULL,
    Omega = Omega,
    Omega_lts = Omega_lts,
    Omega_lts_evaluated = Omega_lts_evaluated,
    omega_by_regime = list(
      sharing = omega_sharing,
      finite = z$omega,
      lts = if (lts) z$omega_lts else NULL
    ),
    residual_by_regime = list(
      sharing = residual_sharing,
      finite = z$residual,
      lts = if (lts) z$residual_lts else NULL
    ),
    Omega_by_regime = list(
      finite = Omega,
      lts = Omega_lts
    ),
    omega_trend = z$omega_trend,
    residual_trend = z$residual_trend,
    tail_covariance_u = tail_covariance_u,
    tail_residual_u = tail_residual_u,
    lambda = lam,
    lambda_by_marker = .sbjm_lambda_by_marker(
      lam, markers, smoothing_scope
    ),
    smoothing_scope = smoothing_scope,
    mean_constraint = mean_constraint,
    nD = nD,
    nE = nE,
    n_functions = n_functions,
    lts = lts,
    basis_extension = basis_extension,
    df = df,
    K = K,
    p = p,
    tau = tau,
    Bfun = Bfun,
    basis_boundary = basis_boundary,
    markers = markers,
    baseline = baseline,
    loglik = fit$estep$ll,
    loglik_path = cycles,
    lambda_trace = lambda_trace,
    iterations = sum(vapply(cycles, nrow, integer(1))),
    attempted_iterations = attempted_iterations,
    converged = fit$converged,
    lambda_converged = lambda_converged,
    hfs_stop_reason = hfs_stop_reason,
    trend_boundary = trend_boundary,
    solve_eigen_fallback = any(solve_method == "eigen", na.rm = TRUE),
    solve_min_rcond = if (any(is.finite(solve_rcond))) {
      min(solve_rcond, na.rm = TRUE)
    } else {
      NA_real_
    },
    solve_max_relative_ridge = if (any(is.finite(solve_ridge))) {
      max(solve_ridge, na.rm = TRUE)
    } else {
      NA_real_
    },
    hfs_relative_jitter = if (is.null(final_hfs)) 0 else
      final_hfs$relative_jitter,
    hfs_excessive_jitter = !is.null(final_hfs) &&
      (!isTRUE(final_hfs$ok) || isTRUE(final_hfs$excessive_jitter))
  )
}
