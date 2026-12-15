#' Prepare one biomarker for the standalone constancy screen
#'
#' The public notation is `tilde_T` for latent event time, `T` for observed
#' time, `Delta` for the event indicator, `V` for baseline covariates, `Y` for
#' the biomarker, and `t` for measurement time. `tilde_T` is intentionally not
#' required by the test; only simulation truth contains it.
bjm_screen_prepare <- function(
    data, id = "subject_id", t = "t", observed_time = "T",
    event = "Delta", value = "Y", baseline = character(),
    standardize_baseline = TRUE, standardize_value = TRUE,
    marker_label = "Y") {
  if (!is.data.frame(data)) stop("data must be a data.frame.", call. = FALSE)
  columns <- c(id, t, observed_time, event, value, baseline)
  if (anyNA(columns) || any(!nzchar(columns)) || anyDuplicated(columns)) {
    stop("column names must be unique, nonempty, and non-missing.",
         call. = FALSE)
  }
  missing <- setdiff(columns, names(data))
  if (length(missing)) {
    stop("data is missing: ", paste(missing, collapse = ", "), call. = FALSE)
  }
  if (!is.logical(standardize_baseline) ||
      length(standardize_baseline) != 1L || is.na(standardize_baseline)) {
    stop("standardize_baseline must be TRUE or FALSE.", call. = FALSE)
  }
  if (!is.logical(standardize_value) || length(standardize_value) != 1L ||
      is.na(standardize_value)) {
    stop("standardize_value must be TRUE or FALSE.", call. = FALSE)
  }

  subject_id <- as.character(data[[id]])
  measurement_time <- as.numeric(data[[t]])
  T_observed <- as.numeric(data[[observed_time]])
  Delta <- as.integer(data[[event]])
  Y <- as.numeric(data[[value]])
  if (anyNA(subject_id) || any(!nzchar(subject_id)) ||
      any(!is.finite(c(measurement_time, T_observed, Y))) ||
      any(!Delta %in% 0:1) || any(T_observed <= 0) ||
      any(measurement_time > T_observed + 1e-12)) {
    stop("id, t, T, Delta, or Y contains an invalid value.", call. = FALSE)
  }
  if (length(baseline)) {
    for (column in baseline) {
      if (!is.numeric(data[[column]]) || any(!is.finite(data[[column]]))) {
        stop("baseline columns must be finite numeric values: ", column,
             call. = FALSE)
      }
    }
  }

  first <- match(unique(subject_id), subject_id)
  ids <- subject_id[first]
  groups <- split(seq_along(subject_id), factor(subject_id, levels = ids))
  constant_columns <- c(observed_time, event, baseline)
  for (column in constant_columns) {
    bad <- vapply(groups, function(index) {
      values <- data[[column]][index]
      length(unique(values)) != 1L
    }, logical(1L))
    if (any(bad)) {
      stop(column, " must be constant within subject; first failures: ",
           paste(head(names(bad)[bad], 5L), collapse = ", "), call. = FALSE)
    }
  }
  if (anyDuplicated(data.frame(subject_id, measurement_time))) {
    stop("each subject-time pair must be unique for the one-marker input.",
         call. = FALSE)
  }

  baseline_values <- data[, baseline, drop = FALSE]
  baseline_labels <- baseline
  baseline_center <- baseline_scale <- numeric(length(baseline))
  names(baseline_center) <- names(baseline_scale) <- baseline
  if (length(baseline)) {
    subject_baseline <- data[first, baseline, drop = FALSE]
    baseline_center <- vapply(subject_baseline, mean, numeric(1L))
    baseline_scale <- vapply(subject_baseline, stats::sd, numeric(1L))
    if (any(!is.finite(baseline_scale) | baseline_scale <= 0)) {
      stop("every baseline covariate must vary across subjects.", call. = FALSE)
    }
    if (standardize_baseline) {
      baseline_values <- as.data.frame(Map(
        function(x, center, scale) (x - center) / scale,
        baseline_values, baseline_center, baseline_scale
      ), check.names = FALSE)
      names(baseline_values) <- baseline
      baseline_labels <- paste0(baseline, " [standardized]")
    }
  }

  value_center <- if (standardize_value) mean(Y) else 0
  value_scale <- if (standardize_value) stats::sd(Y) else 1
  if (!is.finite(value_scale) || value_scale <= 0) {
    stop("the biomarker must have finite positive variation.", call. = FALSE)
  }
  analysis_Y <- (Y - value_center) / value_scale

  internal <- data.frame(
    subject_id = subject_id,
    time = measurement_time,
    fup_time = T_observed,
    evt = Delta,
    y = analysis_Y,
    baseline_values,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
  internal <- internal[order(match(internal$subject_id, ids), internal$time),
                       , drop = FALSE]
  row.names(internal) <- NULL
  structure(list(
    data = internal,
    markers = marker_label,
    baseline = baseline,
    outcome_observed = TRUE,
    recipe = list(
      baseline_labels = baseline_labels,
      baseline_center = baseline_center,
      baseline_scale = baseline_scale,
      standardized = standardize_baseline,
      value_center = value_center,
      value_scale = value_scale,
      value_standardized = standardize_value,
      public_columns = list(
        id = id, t = t, T = observed_time, Delta = event, Y = value,
        V = baseline
      )
    )
  ), class = "bjm_screen_data")
}

print.bjm_screen_data <- function(x, ...) {
  cat("<bjm_screen_data>", length(unique(x$data$subject_id)), "subjects,",
      nrow(x$data), "observations, one marker\n")
  invisible(x)
}
