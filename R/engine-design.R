sbjm_subject_table <- function(long, ids, baseline) {
  .sbjm_frontend_require("data.table")
  if (!data.table::is.data.table(long)) {
    stop("long must be a data.table.", call. = FALSE)
  }
  if (!is.null(baseline) &&
      (!is.character(baseline) || anyNA(baseline))) {
    stop("baseline must be a character vector without NA.", call. = FALSE)
  }
  cols <- c("subject_id", "fup_time", "evt", baseline)
  .sbjm_frontend_check_columns(long, cols, "long")
  keep <- as.character(long[["subject_id"]]) %in% as.character(ids)
  s <- unique(long[keep, cols, with = FALSE], by = "subject_id")
  s[match(as.character(ids), as.character(s[["subject_id"]])), ]
}

sbjm_fit_survival <- function(subject, baseline) {
  .sbjm_frontend_require("survival")
  if (!is.data.frame(subject)) {
    stop("subject must be a data.frame or data.table.", call. = FALSE)
  }
  if (!is.character(baseline) || anyNA(baseline)) {
    stop("baseline must be a character vector without NA.", call. = FALSE)
  }
  .sbjm_frontend_check_columns(
    subject, c("fup_time", "evt", baseline), "subject"
  )
  f <- if (length(baseline)) {
    stats::reformulate(baseline, response = "Surv(fup_time, evt)")
  } else {
    stats::as.formula("Surv(fup_time, evt) ~ 1")
  }
  formula_environment <- new.env(parent = environment(f))
  formula_environment$Surv <- survival::Surv
  environment(f) <- formula_environment
  survival::coxph(f, data = subject, x = TRUE, ties = "breslow")
}

sbjm_surv <- function(fit, newdata, times, baseline_hazard = NULL) {
  .sbjm_frontend_require("survival")
  if (!inherits(fit, "coxph")) {
    stop("fit must be a coxph model.", call. = FALSE)
  }
  if (!is.numeric(times) || anyNA(times)) {
    stop("times must be numeric without NA.", call. = FALSE)
  }
  bh <- if (is.null(baseline_hazard)) {
    survival::basehaz(fit, centered = FALSE)
  } else {
    baseline_hazard
  }
  bh <- bh[order(bh$time), ]
  lp <- pmax(-30, pmin(30, stats::predict(
    fit, newdata = newdata, type = "lp", reference = "zero"
  )))
  ii <- findInterval(pmax(0, times), bh$time)
  H0 <- numeric(length(times))
  H0[ii > 0L] <- bh$hazard[ii[ii > 0L]]
  exp(-outer(exp(lp), H0))          # n x length(times)
}

sbjm_support <- function(subject, survfit_obj, tau, n_int = 8L) {
  .sbjm_frontend_require("data.table")
  .sbjm_frontend_check_columns(
    subject, c("fup_time", "evt"), "subject"
  )
  if (!is.numeric(tau) || length(tau) != 1L || !is.finite(tau) || tau <= 0) {
    stop("tau must be one finite positive value.", call. = FALSE)
  }
  if (!is.numeric(n_int) || length(n_int) != 1L || !is.finite(n_int) ||
      n_int < 1 || n_int != as.integer(n_int)) {
    stop("n_int must be one integer value of at least 1.", call. = FALSE)
  }
  if (!inherits(survfit_obj, "coxph")) {
    stop("survfit_obj must be a coxph model.", call. = FALSE)
  }
  n <- nrow(subject)
  baseline_hazard <- survival::basehaz(survfit_obj, centered = FALSE)
  nodes <- vector("list", n)
  tail_w <- numeric(n)
  for (i in seq_len(n)) {
    fu <- subject$fup_time[i]
    ev <- subject$evt[i]
    if (ev == 1L && fu <= tau) {
      nodes[[i]] <- data.table::data.table(u = fu, p = 1)
      tail_w[i] <- 0
    } else if (fu >= tau) {
      nodes[[i]] <- data.table::data.table(u = numeric(0), p = numeric(0))
      tail_w[i] <- 1
    } else {
      edge <- seq(fu, tau, length.out = n_int + 1L)
      a <- utils::head(edge, -1L)
      b <- utils::tail(edge, -1L)
      S <- sbjm_surv(
        survfit_obj,
        subject[i, ],
        c(a, b, tau),
        baseline_hazard = baseline_hazard
      )
      Sa <- S[1, seq_along(a)]
      Sb <- S[1, length(a) + seq_along(b)]
      Stau <- S[1, length(S)]
      m <- pmax(Sa - Sb, 0)
      keep <- m > 1e-14
      nodes[[i]] <- data.table::data.table(
        u = ((a + b) / 2)[keep],
        p = m[keep]
      )
      tail_w[i] <- Stau
    }
  }
  finite_u <- unlist(lapply(nodes, `[[`, "u"), use.names = FALSE)
  if (length(finite_u) < 2L ||
      diff(range(finite_u)) <= sqrt(.Machine$double.eps)) {
    stop("tau must yield at least two distinct finite support times.",
         call. = FALSE)
  }
  list(nodes = nodes, tail = tail_w)
}


sbjm_basis_maker <- function(boundary, df = 5L, degree = 3L,
                             extension = c("clamp", "linear")) {
  extension <- match.arg(extension)
  degree <- min(as.integer(degree), as.integer(df) - 1L)
  nseg <- as.integer(df) - degree
  spacing <- diff(boundary) / nseg
  knots <- boundary[1L] + seq.int(-degree, nseg + degree) * spacing
  derivative <- if (extension == "linear" && degree > 0L) {
    splines::splineDesign(knots, boundary, ord = degree + 1L,
                          derivs = c(1L, 1L), outer.ok = TRUE)
  } else matrix(0, 2L, as.integer(df))
  function(u) {
    raw_u <- as.numeric(u)
    u <- pmin(pmax(raw_u, boundary[1L]), boundary[2L])
    b <- splines::splineDesign(
      knots = knots, x = u, ord = degree + 1L, outer.ok = TRUE
    )
    b <- matrix(as.numeric(b), nrow = length(u), ncol = as.integer(df))
    if (extension == "linear") {
      left <- which(raw_u < boundary[1L]); right <- which(raw_u > boundary[2L])
      if (length(left)) b[left, ] <- b[left, , drop = FALSE] +
        outer(raw_u[left] - boundary[1L], derivative[1L, ])
      if (length(right)) b[right, ] <- b[right, , drop = FALSE] +
        outer(raw_u[right] - boundary[2L], derivative[2L, ])
    }
    b
  }
}

sbjm_penalty <- function(df, order = 2L) {
  D <- diag(df)
  for (k in seq_len(order)) D <- diff(D)
  crossprod(D)
}

sbjm_subject_data <- function(long, ids, markers, baseline, cutoff = Inf) {
  if (!requireNamespace("data.table", quietly = TRUE)) {
    stop("sbjm_subject_data requires the 'data.table' package.",
         call. = FALSE)
  }
  keep <- as.character(long[["subject_id"]]) %in% as.character(ids) &
    as.character(long[["oc"]]) %in% markers & long[["time"]] <= cutoff
  d <- long[keep, ]
  d <- d[order(d[["subject_id"]])]
  d[["mk"]] <- match(as.character(d[["oc"]]), markers)
  split_idx <- split(
    seq_len(nrow(d)), factor(d[["subject_id"]], levels = as.character(ids))
  )
  lapply(split_idx, function(ix) {
    if (!length(ix)) return(NULL)
    list(y = d[["y"]][ix], t = d[["time"]][ix], mk = d[["mk"]][ix],
         x = if (length(baseline)) {
           as.numeric(d[ix[1L], baseline, with = FALSE])
         } else {
           numeric()
         })
  })
}

sbjm_X_tail <- function(sd, K, p) {
  n <- length(sd$y)
  X <- matrix(0, n, 2L * K + p * K)
  X[cbind(seq_len(n), sd$mk)] <- 1
  X[cbind(seq_len(n), K + sd$mk)] <- sd$t
  for (r in seq_len(p)) X[cbind(seq_len(n), 2L * K + (r - 1L) * K + sd$mk)] <- sd$x[r]
  X
}
