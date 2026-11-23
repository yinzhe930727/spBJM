.sbjm_check_original_trend <- function(trend) {
  neutral <- function(value, target) is.null(value) ||
    (length(value) == 1L && is.finite(value) &&
       abs(value - target) <= sqrt(.Machine$double.eps))
  if (!neutral(trend$center, 0) || !neutral(trend$scale, 1))
    stop("log-linear trends use the original, uncentered Ttilde scale.")
}

sbjm_Omega <- function(spec, rho = NULL, u = NULL, trend = NULL) {
  if (is.numeric(spec)) {
    spec <- list(family = "HCS", sd = spec, rho = rho)
  } else {
    if (!is.null(rho)) {
      stop("rho is only the second argument in the legacy sbjm_Omega(sb, rho) call.")
    }
    if (!is.list(spec) || !length(spec)) {
      stop("spec must be a covariance specification list.")
    }
  }

  family_value <- spec[["family"]]
  if (is.null(family_value)) family_value <- spec[[1L]]
  family <- toupper(as.character(family_value)[1L])
  aliases <- c(RR = "RR_DIAG", RRDIAG = "RR_DIAG")
  if (family %in% names(aliases)) family <- aliases[[family]]
  allowed <- c(
    "HCS", "IND", "RR_DIAG", "UN", "BLOCK_DIAG", "BLOCK_HCS"
  )
  if (length(family) != 1L || is.na(family) || !family %in% allowed) {
    stop("unknown covariance structure.")
  }

  take <- function(name, position) {
    named <- spec[[name]]
    if (!is.null(named)) return(named)
    if (length(spec) >= position) spec[[position]] else NULL
  }
  take_sd <- function(position = 2L) {
    value <- as.numeric(take("sd", position))
    if (!length(value) || any(!is.finite(value)) || any(value <= 0)) {
      stop("sd must contain finite positive standard deviations.")
    }
    value
  }
  take_chol <- function(value, size = NULL, label = "chol") {
    valid_size <- is.null(size) ||
      (is.matrix(value) && nrow(value) == size && ncol(value) == size)
    if (!is.matrix(value) || !is.numeric(value) || !nrow(value) ||
        nrow(value) != ncol(value) || !valid_size ||
        any(!is.finite(value)) ||
        any(abs(value[upper.tri(value)]) > 1e-12) ||
        any(diag(value) <= 0)) {
      stop(
        label,
        " must be a finite square lower-triangular matrix with positive diagonal."
      )
    }
    value
  }

  if (family == "HCS") {
    sd <- take_sd()
    q <- length(sd)
    rho_value <- take("rho", 3L)
    if (q == 1L && is.null(rho_value)) rho_value <- 0
    if (length(rho_value) != 1L || !is.finite(rho_value)) {
      stop("HCS rho must be one finite value.")
    }
    lower <- if (q > 1L) -1 / (q - 1L) else -Inf
    if (rho_value <= lower || rho_value >= 1) {
      stop("HCS rho is outside its positive-definite interval.")
    }
    C0 <- matrix(rho_value, q, q)
    diag(C0) <- 1
    Omega <- (sd %o% sd) * C0
  } else if (family == "IND") {
    sd <- take_sd()
    q <- length(sd)
    Omega <- diag(sd^2, q, q)
  } else if (family == "RR_DIAG") {
    loadings <- take("loadings", 2L)
    if (!is.matrix(loadings) || !is.numeric(loadings) ||
        !nrow(loadings) || !ncol(loadings) || any(!is.finite(loadings))) {
      stop("RR_DIAG loadings must be a finite non-empty matrix.")
    }
    q <- nrow(loadings)
    uniqueness_sd <- as.numeric(take("uniqueness_sd", 3L))
    if (length(uniqueness_sd) != q ||
        any(!is.finite(uniqueness_sd)) || any(uniqueness_sd <= 0)) {
      stop("RR_DIAG uniqueness_sd must contain q positive values.")
    }
    Omega <- tcrossprod(loadings) + diag(uniqueness_sd^2, q, q)
  } else if (family == "UN") {
    chol_factor <- take_chol(take("chol", 2L), label = "UN chol")
    q <- nrow(chol_factor)
    Omega <- tcrossprod(chol_factor)
  } else {
    block_chol <- take("block_chol", 2L)
    if (!is.list(block_chol) || !length(block_chol)) {
      stop("block_chol must be a non-empty list of 2 x 2 Cholesky factors.")
    }
    block_chol <- lapply(
      seq_along(block_chol),
      function(m) take_chol(
        block_chol[[m]],
        size = 2L,
        label = paste0("block_chol[[", m, "]]")
      )
    )
    K <- length(block_chol)
    q <- 2L * K
    L_block <- matrix(0, q, q)
    for (m in seq_len(K)) {
      index <- 2L * m + c(-1L, 0L)
      L_block[index, index] <- block_chol[[m]]
    }

    if (family == "BLOCK_DIAG") {
      Omega <- tcrossprod(L_block)
    } else {
      if (K < 2L) {
        stop("BLOCK_HCS requires at least two marker blocks.")
      }
      rho_marker <- take("rho_marker", 3L)
      lower <- -1 / (K - 1L)
      if (length(rho_marker) != 1L || !is.finite(rho_marker) ||
          rho_marker <= lower || rho_marker >= 1) {
        stop(
          "BLOCK_HCS rho_marker is outside its positive-definite interval."
        )
      }
      C_marker <- matrix(rho_marker, K, K)
      diag(C_marker) <- 1
      C_block <- kronecker(C_marker, diag(1, 2L, 2L))
      Omega <- L_block %*% C_block %*% t(L_block)
    }
  }

  if (!is.null(trend)) {
    if (!is.list(trend) || length(u) != 1L || !is.finite(u)) {
      stop("a trend requires a list and one finite u value.")
    }
    slope <- as.numeric(trend$slope)
    block_size <- if (is.null(trend$block_size)) {
      if (length(slope) == 1L) q else NA_integer_
    } else {
      as.integer(trend$block_size)
    }
    if (!length(slope) || any(!is.finite(slope)) ||
        length(block_size) != 1L || is.na(block_size) || block_size < 1L ||
        length(slope) * block_size != q) {
      stop("trend must give one finite slope per marker block.")
    }
    .sbjm_check_original_trend(trend)
    sd_multiplier <- exp(0.5 * rep(slope, each = block_size) * u)
    Omega <- (sd_multiplier %o% sd_multiplier) * Omega
  }

  if (any(!is.finite(Omega)) ||
      inherits(try(chol(Omega), silent = TRUE), "try-error")) {
    stop("constructed covariance is not finite positive definite.")
  }
  unname((Omega + t(Omega)) / 2)
}

sbjm_pieces <- function(r, Z, R, Omega, Oinv = NULL, logdetO = NULL) {
  r <- as.numeric(r)
  Z <- as.matrix(Z)
  n <- length(r)
  q <- ncol(Z)
  if (nrow(Z) != n || !q || any(!is.finite(Z))) {
    stop("Z must be a finite n by q random-effect design.")
  }
  diagonal_R <- !is.matrix(R)
  if (!diagonal_R) {
    if (!identical(dim(R), c(n, n)) || any(!is.finite(R))) {
      stop("matrix R must be finite and n by n.")
    }
    Rmat <- (R + t(R)) / 2
    cR <- tryCatch(chol(Rmat), error = function(e) NULL)
    if (is.null(cR)) stop("R must be positive definite.")
  } else {
    R <- as.numeric(R)
    if (length(R) != n || any(!is.finite(R)) || any(R <= 0)) {
      stop("vector R must contain n positive residual variances.")
    }
  }
  if (!is.matrix(Omega) || !identical(dim(Omega), c(q, q)) ||
      any(!is.finite(Omega))) {
    stop("Omega must be a finite q by q covariance matrix.")
  }
  cO <- tryCatch(chol((Omega + t(Omega)) / 2), error = function(e) NULL)
  if (is.null(cO)) stop("Omega must be positive definite.")
  if (is.null(Oinv)) Oinv <- chol2inv(cO)
  if (!is.matrix(Oinv) || !identical(dim(Oinv), c(q, q)) ||
      any(!is.finite(Oinv))) {
    stop("Oinv must be a finite q by q matrix.")
  }
  symmetry_tolerance <- sqrt(.Machine$double.eps) *
    max(1, max(abs(Oinv)))
  if (max(abs(Oinv - t(Oinv))) > symmetry_tolerance) {
    stop("Oinv must be symmetric.")
  }
  Oinv <- (Oinv + t(Oinv)) / 2
  if (is.null(logdetO)) logdetO <- 2 * sum(log(diag(cO)))
  if (length(logdetO) != 1L || !is.finite(logdetO)) {
    stop("logdetO must be one finite value.")
  }
  compiled <- cpp_sbjm_gaussian_kernel(
    r, Z, if (diagonal_R) R else Rmat, Oinv, logdetO,
    return_rinv = TRUE
  )
  list(
    ll = compiled$ll, C = compiled$C, m = drop(compiled$m),
    Rinv = compiled$Rinv, ZtRZ = compiled$ZtRZ
  )
}

.sbjm_solve_diagnostic <- function(A, b, base = 1e-8) {
  sc <- mean(abs(diag(A))) + 1e-12
  ch0 <- tryCatch(chol(A), error = function(e) NULL)
  raw_rcond <- if (is.null(ch0)) 0 else rcond(ch0)
  for (k in 0:8) {
    Ak <- A; diag(Ak) <- diag(Ak) + base * sc * 10^k
    ch <- tryCatch(chol(Ak), error = function(e) NULL)
    if (!is.null(ch) && rcond(ch) > 1e-6) {
      return(list(
        value = drop(backsolve(ch, forwardsolve(t(ch), b))),
        method = "chol", rcond = raw_rcond,
        relative_ridge = base * 10^k
      ))
    }
  }
  ee <- eigen((A + t(A)) / 2, symmetric = TRUE)
  keep <- ee$values > max(abs(ee$values)) * sqrt(.Machine$double.eps)
  if (!any(keep)) stop("penalized normal equations have zero numerical rank")
  list(
    value = drop(ee$vectors[, keep, drop = FALSE] %*%
      (crossprod(ee$vectors[, keep, drop = FALSE], b) / ee$values[keep])),
    method = "eigen", rcond = raw_rcond, relative_ridge = NA_real_
  )
}

sbjm_solve <- function(A, b, base = 1e-8)
  .sbjm_solve_diagnostic(A, b, base)$value

.sbjm_fit_qualified <- function(
    fit, min_rcond = sqrt(sqrt(.Machine$double.eps))) {
  (!identical(fit$lts, FALSE) || isTRUE(fit$quadrature_ok)) &&
    identical(fit$converged, TRUE) &&
    identical(fit$lambda_converged, TRUE) &&
    identical(fit$trend_boundary, FALSE) &&
    identical(fit$solve_eigen_fallback, FALSE) &&
    identical(fit$hfs_excessive_jitter, FALSE) &&
    is.numeric(fit$solve_min_rcond) &&
    length(fit$solve_min_rcond) == 1L &&
    is.finite(fit$solve_min_rcond) &&
    fit$solve_min_rcond >= min_rcond
}
