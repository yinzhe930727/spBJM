.sbjm_tdroc <- function(risk, time, event, horizon, span, n_grid) {
  fun <- tdROC::tdROC
  env <- new.env(parent = environment(fun))
  env$Surv <- survival::Surv
  environment(fun) <- env
  env$tdROC <- fun
  result <- suppressMessages(fun(
    X = risk, Y = time, delta = event, tau = horizon, span = span,
    n.grid = n_grid, nboot = 0L, method = "both", output = "both"
  ))
  if (!is.list(result$main_res) ||
      is.null(result$main_res$AUC.empirical) ||
      is.null(result$main_res$AUC.integral) ||
      is.null(result$calibration_res[["BrierScore"]])) {
    stop("tdROC returned an unsupported result structure.", call. = FALSE)
  }
  c(
    AUC = as.numeric(result$main_res$AUC.empirical),
    AUC_integral = as.numeric(result$main_res$AUC.integral),
    BS = as.numeric(result$calibration_res[["BrierScore"]])
  )
}

.sbjm_censoring_fit <- function(data, baseline, model) {
  if (model == "marginal") {
    return(list(
      model = model,
      fit = survival::survfit(
        survival::Surv(resid_time, 1 - event) ~ 1, data = data
      )
    ))
  }
  if (!length(baseline)) {
    stop("censoring = 'cox' requires at least one baseline covariate.",
         call. = FALSE)
  }
  formula <- stats::reformulate(
    baseline, response = "Surv(resid_time, 1 - event)"
  )
  env <- new.env(parent = environment(formula))
  env$Surv <- survival::Surv
  environment(formula) <- env
  fit <- survival::coxph(formula, data = data, ties = "breslow")
  if (any(!is.finite(stats::coef(fit)))) {
    stop("the censoring Cox model has non-finite coefficients.",
         call. = FALSE)
  }
  list(model = model, fit = fit,
       hazard = survival::basehaz(fit, centered = FALSE))
}

.sbjm_censoring_survival <- function(fit, time, newdata, left = FALSE) {
  if (!length(time)) return(numeric())
  if (left) {
    time <- time - sqrt(.Machine$double.eps) * pmax(1, abs(time))
  }
  time <- pmax(as.numeric(time), 0)
  if (fit$model == "marginal") {
    index <- findInterval(time, fit$fit$time)
    value <- rep(1, length(time))
    value[index > 0L] <- fit$fit$surv[index[index > 0L]]
  } else {
    index <- findInterval(time, fit$hazard$time)
    cumulative <- numeric(length(time))
    cumulative[index > 0L] <- fit$hazard$hazard[index[index > 0L]]
    lp <- stats::predict(
      fit$fit, newdata = newdata, type = "lp", reference = "zero"
    )
    value <- exp(-cumulative * exp(pmin(30, pmax(-30, lp))))
  }
  if (any(!is.finite(value))) {
    stop("the censoring model produced non-finite survival probabilities.",
         call. = FALSE)
  }
  value
}

.sbjm_weighted_auc <- function(case_risk, control_risk,
                               case_weight, control_weight) {
  order <- order(control_risk)
  control_risk <- control_risk[order]
  control_weight <- control_weight[order]
  group <- cumsum(c(TRUE, diff(control_risk) != 0))
  weight <- as.numeric(rowsum(control_weight, group, reorder = FALSE))
  value <- control_risk[!duplicated(group)]
  cumulative <- cumsum(weight)
  le <- findInterval(case_risk, value)
  weight_le <- ifelse(le == 0L, 0, cumulative[pmax(le, 1L)])
  equal <- match(case_risk, value, nomatch = 0L)
  weight_equal <- ifelse(equal == 0L, 0, weight[pmax(equal, 1L)])
  concordance <- (weight_le - 0.5 * weight_equal) / sum(control_weight)
  stats::weighted.mean(concordance, case_weight)
}

.sbjm_ipcw <- function(risk, data, horizon, censoring_fit, min_censoring) {
  case <- data$event == 1L & data$resid_time <= horizon
  control <- data$resid_time > horizon
  case_g <- .sbjm_censoring_survival(
    censoring_fit, data$resid_time[case], data[case, , drop = FALSE], TRUE
  )
  control_g <- .sbjm_censoring_survival(
    censoring_fit, rep(horizon, sum(control)), data[control, , drop = FALSE]
  )
  floor_count <- sum(c(case_g, control_g) < min_censoring)
  case_weight <- 1 / pmax(case_g, min_censoring)
  control_weight <- 1 / pmax(control_g, min_censoring)
  weight <- numeric(nrow(data))
  weight[case] <- case_weight
  weight[control] <- control_weight
  known <- case | control
  list(
    AUC = if (any(case) && any(control)) {
      .sbjm_weighted_auc(
        risk[case], risk[control], case_weight, control_weight
      )
    } else NA_real_,
    BS = if (any(known)) {
      sum(weight * (as.numeric(case) - risk)^2) / nrow(data)
    } else NA_real_,
    max_ipcw = if (any(known)) max(weight[known]) else NA_real_,
    ipcw_floor_count = floor_count
  )
}

.sbjm_timeroc <- function(risk, data, horizon, baseline, censoring) {
  if (!requireNamespace("timeROC", quietly = TRUE)) {
    stop("backend = 'timeROC' requires the 'timeROC' package.",
         call. = FALSE)
  }
  fun <- timeROC::timeROC
  env <- new.env(parent = environment(fun))
  env$Surv <- survival::Surv
  environment(fun) <- env
  args <- list(
    T = data$resid_time, delta = data$event, marker = risk, cause = 1,
    weighting = censoring, times = horizon, iid = FALSE
  )
  if (censoring == "cox") {
    if (!length(baseline)) {
      stop("censoring = 'cox' requires at least one baseline covariate.",
           call. = FALSE)
    }
    args$other_markers <- as.matrix(data[, baseline, drop = FALSE])
  }
  result <- suppressMessages(do.call(fun, args))
  auc <- utils::tail(as.numeric(result$AUC), 1L)
  if (length(auc) != 1L || !is.finite(auc)) {
    stop("timeROC returned a non-finite AUC.", call. = FALSE)
  }
  auc
}

.sbjm_cell_status <- function(case, control) {
  problem <- c(if (!any(case)) "no_cases", if (!any(control)) "no_controls")
  if (length(problem)) paste(problem, collapse = ";") else "ok"
}

#' Evaluate dynamic prediction performance
#'
#' Computes time-dependent AUC and Brier score for every landmark/horizon cell.
#' The default `tdROC` backend obtains both metrics from [tdROC::tdROC()]. The
#' `ipcw` backend implements cumulative/dynamic AUC and Brier score locally;
#' `timeROC` uses [timeROC::timeROC()] for AUC and the same local Brier score.
#' No requested backend or censoring model silently falls back to another.
#'
#' @param prediction A `spline_bjm_prediction` with observed outcomes.
#' @param backend `"tdROC"` (default), `"ipcw"`, or `"timeROC"`.
#' @param censoring Marginal Kaplan--Meier or Cox censoring weights for local
#'   IPCW calculations and `timeROC`.
#' @param ipcw_source Estimate the local Brier/AUC censoring model from the
#'   evaluation cohort (default) or model-training cohort. `timeROC` always
#'   estimates its own AUC weights from evaluation
#'   outcomes, and `tdROC` uses its native marker-dependent estimator.
#' @param span,n_grid Kernel span and ROC-grid size for `tdROC`.
#' @param min_censoring Lower bound for estimated censoring survival in local
#'   IPCW calculations.
#'
#' @return A data frame with AUC, Brier score (`BS`), cell counts, estimator and
#'   weight provenance, IPCW diagnostics, and status. `AUC_integral` is also
#'   populated by tdROC; the main `AUC` column is its empirical estimator.
#' @export
sbjm_evaluate <- function(
    prediction, backend = c("tdROC", "ipcw", "timeROC"),
    censoring = c("marginal", "cox"),
    ipcw_source = c("evaluation", "training"), span = 0.1,
    n_grid = 1000L, min_censoring = 1e-6) {
  if (!inherits(prediction, "spline_bjm_prediction")) {
    stop("prediction must come from predict.spline_bjm().", call. = FALSE)
  }
  if (!isTRUE(prediction$outcome_observed)) {
    stop("prediction has no observed outcomes to evaluate.", call. = FALSE)
  }
  backend <- match.arg(backend)
  censoring <- match.arg(censoring)
  ipcw_source <- match.arg(ipcw_source)
  if (length(span) != 1L || !is.finite(span) || span <= 0 || span > 1 ||
      length(n_grid) != 1L || !is.finite(n_grid) || n_grid < 2 ||
      n_grid != as.integer(n_grid) || length(min_censoring) != 1L ||
      !is.finite(min_censoring) || min_censoring <= 0 ||
      min_censoring >= 1) {
    stop("invalid evaluation tuning parameter.", call. = FALSE)
  }
  rows <- lapply(prediction$panels, function(panel) {
    data <- as.data.frame(panel$subject)
    data$event <- as.integer(data$evt)
    data$resid_time <- data$fup_time - panel$landmark
    if (!identical(dim(panel$risk), c(nrow(data), length(panel$horizon)))) {
      stop("prediction panel dimensions are inconsistent.", call. = FALSE)
    }
    censoring_fit <- NULL
    brier_source <- NA_character_
    if (backend != "tdROC") {
      source <- if (ipcw_source == "evaluation") {
        data
      } else {
        if (is.null(prediction$training_subject)) {
          stop("training-subject outcomes are unavailable for IPCW.",
               call. = FALSE)
        }
        source <- as.data.frame(prediction$training_subject)
        source <- source[source$fup_time > panel$landmark, , drop = FALSE]
        source$event <- as.integer(source$evt)
        source$resid_time <- source$fup_time - panel$landmark
        source
      }
      if (!nrow(source)) {
        stop("no subjects are available to fit the censoring model.",
             call. = FALSE)
      }
      censoring_fit <- .sbjm_censoring_fit(
        source, prediction$baseline, censoring
      )
      brier_source <- paste(ipcw_source, censoring, sep = ":")
    }
    do.call(rbind, lapply(seq_along(panel$horizon), function(j) {
      horizon <- panel$horizon[j]
      risk <- as.numeric(panel$risk[, j])
      if (any(!is.finite(risk))) {
        stop("prediction contains non-finite risks.", call. = FALSE)
      }
      if (any(risk < -1e-12 | risk > 1 + 1e-12)) {
        stop("prediction contains risks outside [0, 1].", call. = FALSE)
      }
      risk <- pmin(1, pmax(0, risk))
      case <- data$event == 1L & data$resid_time <= horizon
      control <- data$resid_time > horizon
      status <- .sbjm_cell_status(case, control)
      own <- NULL
      if (backend == "tdROC") {
        metric <- if (status == "ok") {
          .sbjm_tdroc(
            risk, data$resid_time, data$event, horizon, span,
            as.integer(n_grid)
          )
        } else c(AUC = NA_real_, AUC_integral = NA_real_, BS = NA_real_)
        auc_estimator <- "tdROC empirical"
        brier_estimator <- "tdROC"
        auc_source <- brier_source <- "evaluation:tdROC-native"
      } else {
        own <- .sbjm_ipcw(
          risk, data, horizon, censoring_fit, min_censoring
        )
        auc <- if (backend == "timeROC" && status == "ok") {
          .sbjm_timeroc(risk, data, horizon, prediction$baseline, censoring)
        } else own$AUC
        metric <- c(AUC = auc, AUC_integral = NA_real_, BS = own$BS)
        auc_estimator <- if (backend == "timeROC") {
          "timeROC cumulative/dynamic"
        } else "in-package cumulative/dynamic IPCW"
        brier_estimator <- "in-package IPCW"
        auc_source <- if (backend == "timeROC") {
          paste("evaluation", censoring, sep = ":")
        } else brier_source
      }
      if (status == "ok" && any(!is.finite(metric[c("AUC", "BS")]))) {
        stop(backend, " returned a non-finite metric.", call. = FALSE)
      }
      data.frame(
        landmark = panel$landmark, horizon = horizon,
        AUC = unname(metric[["AUC"]]),
        AUC_integral = unname(metric[["AUC_integral"]]),
        BS = unname(metric[["BS"]]), n_at_risk = nrow(data),
        n_event = sum(case), n_control = sum(control),
        n_censored_before_horizon = sum(!case & !control),
        backend = backend, auc_estimator = auc_estimator,
        brier_estimator = brier_estimator,
        auc_weight_source = auc_source,
        brier_weight_source = brier_source,
        max_ipcw = if (is.null(own)) NA_real_ else own$max_ipcw,
        ipcw_floor_count = if (is.null(own)) NA_integer_ else
          own$ipcw_floor_count,
        status = status, stringsAsFactors = FALSE
      )
    }))
  })
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}
