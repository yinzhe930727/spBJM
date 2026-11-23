.sbjm_transform_specs <- function(transform, markers) {
  out <- setNames(
    replicate(length(markers), list(name = "identity"), simplify = FALSE),
    markers
  )
  if (is.null(transform)) return(out)
  if (is.character(transform)) transform <- as.list(transform)
  if (!is.list(transform) || is.null(names(transform)) ||
      any(!nzchar(names(transform))) || anyDuplicated(names(transform))) {
    stop("transform must be a uniquely named list or character vector.",
         call. = FALSE)
  }
  unknown <- setdiff(names(transform), markers)
  if (length(unknown)) {
    stop("transform names unknown markers: ", paste(unknown, collapse = ", "),
         ".", call. = FALSE)
  }
  for (marker in names(transform)) {
    spec <- transform[[marker]]
    if (is.character(spec) && length(spec) == 1L) spec <- list(name = spec)
    if (!is.list(spec) || length(spec$name) != 1L) {
      stop("transform for '", marker, "' must name one transformation.",
           call. = FALSE)
    }
    spec$name <- tolower(as.character(spec$name))
    if (spec$name == "none") spec$name <- "identity"
    if (!spec$name %in% c("identity", "log", "log1p", "sqrt", "power")) {
      stop("unknown transform for '", marker, "': ", spec$name, ".",
           call. = FALSE)
    }
    if (spec$name == "power") {
      spec$power <- as.numeric(spec$power)
      spec$scale <- if (is.null(spec$scale)) 1 else as.numeric(spec$scale)
      spec$shift <- if (is.null(spec$shift)) 0 else as.numeric(spec$shift)
      if (length(spec$power) != 1L || length(spec$scale) != 1L ||
          length(spec$shift) != 1L ||
          any(!is.finite(c(spec$power, spec$scale, spec$shift))) ||
          spec$scale == 0) {
        stop("power transform for '", marker,
             "' needs finite power, nonzero scale, and finite shift.",
             call. = FALSE)
      }
    } else {
      spec <- list(name = spec$name)
    }
    out[[marker]] <- spec
  }
  out
}

.sbjm_transform <- function(x, spec, marker) {
  bad <- function(message) stop("marker '", marker, "' ", message,
                                call. = FALSE)
  if (spec$name == "log") {
    if (any(x <= 0, na.rm = TRUE)) bad("must be positive for log().")
    x <- log(x)
  } else if (spec$name == "log1p") {
    if (any(x <= -1, na.rm = TRUE)) bad("must exceed -1 for log1p().")
    x <- log1p(x)
  } else if (spec$name == "sqrt") {
    if (any(x < 0, na.rm = TRUE)) bad("must be nonnegative for sqrt().")
    x <- sqrt(x)
  } else if (spec$name == "power") {
    z <- spec$scale * x + spec$shift
    noninteger <- abs(spec$power - round(spec$power)) >
      sqrt(.Machine$double.eps)
    if ((noninteger && any(z < 0, na.rm = TRUE)) ||
        (spec$power < 0 && any(z == 0, na.rm = TRUE))) {
      bad("is outside the domain of its power transform.")
    }
    x <- z^spec$power
  }
  if (any(!is.finite(x) & !is.na(x))) bad("produced non-finite values.")
  x
}

.sbjm_baseline_formula <- function(baseline) {
  if (is.null(baseline)) return(stats::as.formula("~ 1", env = baseenv()))
  if (is.character(baseline)) {
    if (anyNA(baseline) || any(!nzchar(baseline))) {
      stop("baseline column names must be nonempty and non-missing.",
           call. = FALSE)
    }
    baseline <- stats::reformulate(unique(baseline))
  }
  if (!inherits(baseline, "formula") || length(baseline) != 2L) {
    stop("baseline must be NULL, column names, or a one-sided formula.",
         call. = FALSE)
  }
  validate <- function(x) {
    if (is.symbol(x)) {
      if (identical(as.character(x), ".")) {
        stop("baseline formulas cannot use '.'.", call. = FALSE)
      }
      return(invisible(NULL))
    }
    if (is.numeric(x) && length(x) == 1L && x %in% 0:1) {
      return(invisible(NULL))
    }
    if (!is.call(x) || !as.character(x[[1L]]) %in% c("+", "-", "*", ":", "(")) {
      stop("baseline formulas may contain only column names, interactions, ",
           "and intercept controls; transform variables before sbjm_prepare().",
           call. = FALSE)
    }
    lapply(as.list(x)[-1L], validate)
    invisible(NULL)
  }
  validate(baseline[[2L]])
  environment(baseline) <- baseenv()
  baseline
}

.sbjm_first_rows <- function(id) match(unique(id), id)

.sbjm_constant_by_subject <- function(data, id, columns, label) {
  if (!length(columns)) return(invisible(NULL))
  .sbjm_frontend_check_columns(data, columns, "data")
  groups <- split(seq_len(nrow(data)), id)
  for (column in columns) {
    bad <- names(Filter(function(i) {
      value <- data[[column]][i]
      anyNA(value) || length(unique(value)) != 1L
    }, groups))
    if (length(bad)) {
      stop(label, " '", column, "' must be observed and constant within ",
           "subject; offending ids: ", paste(utils::head(bad, 5L),
                                               collapse = ", "), ".",
           call. = FALSE)
    }
  }
  invisible(NULL)
}

.sbjm_check_standardized_baseline <- function(subject, columns,
                                              tolerance = 1e-6) {
  continuous <- columns[vapply(columns, function(column) {
    is.numeric(subject[[column]]) &&
      length(unique(subject[[column]])) > 2L
  }, logical(1))]
  bad <- continuous[vapply(continuous, function(column) {
    value <- subject[[column]]
    center <- mean(value)
    scale <- stats::sd(value)
    !is.finite(center) || !is.finite(scale) ||
      abs(center) > tolerance || abs(scale - 1) > tolerance
  }, logical(1))]
  if (length(bad)) {
    stop(
      "continuous baseline covariates must be standardized before ",
      "sbjm_prepare() using the training-subject mean and sample standard ",
      "deviation; not standardized: ", paste(bad, collapse = ", "), ".",
      call. = FALSE
    )
  }
  invisible(NULL)
}

.sbjm_baseline_matrix <- function(subject, formula, recipe = NULL) {
  if (is.null(recipe)) {
    frame <- stats::model.frame(
      formula, subject, na.action = stats::na.fail, drop.unused.levels = TRUE
    )
    terms <- stats::terms(formula, data = frame)
    matrix <- stats::model.matrix(terms, frame)
    contrasts <- attr(matrix, "contrasts")
    keep <- colnames(matrix) != "(Intercept)"
    matrix <- matrix[, keep, drop = FALSE]
    list(
      matrix = matrix,
      terms = terms,
      xlevels = stats::.getXlevels(terms, frame),
      contrasts = contrasts,
      labels = colnames(matrix)
    )
  } else {
    frame <- stats::model.frame(
      recipe$baseline_terms, subject, xlev = recipe$baseline_xlevels,
      na.action = stats::na.fail
    )
    matrix <- stats::model.matrix(
      recipe$baseline_terms, frame,
      contrasts.arg = recipe$baseline_contrasts
    )
    matrix <- matrix[, colnames(matrix) != "(Intercept)", drop = FALSE]
    if (!identical(colnames(matrix), recipe$baseline_labels)) {
      stop("newdata produced a different baseline design matrix.",
           call. = FALSE)
    }
    list(matrix = matrix)
  }
}

.sbjm_prepare_impl <- function(data, mapping = NULL, recipe = NULL,
                               require_outcome = TRUE) {
  if (!is.data.frame(data)) stop("data must be a data frame.", call. = FALSE)
  data <- as.data.frame(data, stringsAsFactors = FALSE)
  learning <- is.null(recipe)
  if (!learning) {
    if (!inherits(recipe, "sbjm_recipe") || !identical(recipe$schema, 1L)) {
      stop("recipe is not a supported sbjm_recipe.", call. = FALSE)
    }
    mapping <- recipe$mapping
  }
  required <- c(mapping$id, mapping$time)
  .sbjm_frontend_check_columns(data, required, "data")
  if (anyNA(data[[mapping$id]])) stop("subject ids cannot be missing.", call. = FALSE)
  id <- as.character(data[[mapping$id]])
  if (any(!nzchar(id))) stop("subject ids cannot be empty.", call. = FALSE)
  if (!is.numeric(data[[mapping$time]]) ||
      any(!is.finite(data[[mapping$time]]))) {
    stop("measurement time must be finite and numeric.", call. = FALSE)
  }

  have_outcome <- all(c(mapping$event_time, mapping$event) %in% names(data))
  partial_outcome <- any(c(mapping$event_time, mapping$event) %in% names(data))
  if (require_outcome && !have_outcome) {
    stop("data must contain both event-time and event columns.", call. = FALSE)
  }
  if (!have_outcome && partial_outcome) {
    stop("newdata must contain both outcome columns or neither.", call. = FALSE)
  }
  if (have_outcome) {
    if (!is.numeric(data[[mapping$event_time]]) ||
        any(!is.finite(data[[mapping$event_time]])) ||
        any(data[[mapping$event_time]] <= 0)) {
      stop("event time must be finite, numeric, and positive.",
           call. = FALSE)
    }
    event <- if (is.factor(data[[mapping$event]])) {
      suppressWarnings(as.numeric(as.character(data[[mapping$event]])))
    } else {
      as.numeric(data[[mapping$event]])
    }
    if (anyNA(event) || any(!event %in% 0:1)) {
      stop("event must be coded 0/1.", call. = FALSE)
    }
    data[[mapping$event]] <- as.integer(event)
    .sbjm_constant_by_subject(
      data, id, c(mapping$event_time, mapping$event), "outcome"
    )
  }

  formula <- if (learning) mapping$baseline else recipe$baseline_formula
  baseline_vars <- all.vars(formula)
  .sbjm_constant_by_subject(data, id, baseline_vars, "baseline covariate")
  first <- .sbjm_first_rows(id)
  subject_raw <- data[first, , drop = FALSE]
  subject_id <- id[first]
  if (learning) {
    .sbjm_check_standardized_baseline(subject_raw, baseline_vars)
  }
  baseline <- .sbjm_baseline_matrix(subject_raw, formula, recipe)
  baseline_names <- if (learning) {
    if (ncol(baseline$matrix)) paste0(".x", seq_len(ncol(baseline$matrix))) else
      character()
  } else {
    recipe$baseline_columns
  }
  colnames(baseline$matrix) <- baseline_names
  subject <- data.frame(subject_id = subject_id, stringsAsFactors = FALSE)
  if (have_outcome) {
    subject$fup_time <- as.numeric(subject_raw[[mapping$event_time]])
    subject$evt <- as.integer(subject_raw[[mapping$event]])
  } else {
    subject$fup_time <- Inf
    subject$evt <- 0L
  }
  subject <- cbind(subject, as.data.frame(baseline$matrix, check.names = FALSE))

  markers <- if (learning) mapping$markers else recipe$markers
  if (mapping$format == "wide") {
    .sbjm_frontend_check_columns(data, markers, "data")
    if (any(!vapply(data[markers], is.numeric, logical(1)))) {
      stop("wide marker columns must be numeric.", call. = FALSE)
    }
    raw <- data.table::melt(
      data.table::as.data.table(data),
      id.vars = c(mapping$id, mapping$time), measure.vars = markers,
      variable.name = "oc", value.name = "y_raw",
      variable.factor = FALSE, na.rm = TRUE
    )
    long <- data.frame(
      subject_id = as.character(raw[[mapping$id]]),
      time = as.numeric(raw[[mapping$time]]),
      oc = as.character(raw$oc), y_raw = as.numeric(raw$y_raw),
      stringsAsFactors = FALSE
    )
  } else {
    .sbjm_frontend_check_columns(data, c(mapping$marker, mapping$value), "data")
    if (!is.numeric(data[[mapping$value]])) {
      stop("the long-format marker value column must be numeric.",
           call. = FALSE)
    }
    long <- data.frame(
      subject_id = id, time = as.numeric(data[[mapping$time]]),
      oc = as.character(data[[mapping$marker]]),
      y_raw = as.numeric(data[[mapping$value]]), stringsAsFactors = FALSE
    )
    long <- long[long$oc %in% markers & !is.na(long$y_raw), , drop = FALSE]
  }
  if (!nrow(long)) stop("no usable marker observations remain.", call. = FALSE)
  duplicate <- duplicated(long[c("subject_id", "time", "oc")])
  if (any(duplicate)) {
    bad <- long[which(duplicate)[1L], c("subject_id", "time", "oc")]
    stop("duplicate subject/time/marker observation: ",
         paste(unlist(bad, use.names = FALSE), collapse = "/"), ".",
         call. = FALSE)
  }
  missing_markers <- setdiff(markers, unique(long$oc))
  if (length(missing_markers)) {
    stop("no observations for markers: ", paste(missing_markers, collapse = ", "),
         ".", call. = FALSE)
  }
  transform <- if (learning) mapping$transform else recipe$transform
  long$y <- NA_real_
  for (marker in markers) {
    take <- long$oc == marker
    long$y[take] <- .sbjm_transform(long$y_raw[take], transform[[marker]], marker)
  }
  if (any(!is.finite(long$y))) {
    stop("marker values must be finite after transformation.", call. = FALSE)
  }
  if (learning) {
    center <- setNames(numeric(length(markers)), markers)
    scale <- setNames(rep(1, length(markers)), markers)
    if (mapping$standardize) {
      center[] <- vapply(markers, function(marker) mean(long$y[long$oc == marker]),
                         numeric(1))
      scale[] <- vapply(markers, function(marker) stats::sd(long$y[long$oc == marker]),
                        numeric(1))
      bad <- names(scale)[!is.finite(scale) | scale <= 0]
      if (length(bad)) {
        stop("cannot standardize markers with zero or undefined variation: ",
             paste(bad, collapse = ", "), ".", call. = FALSE)
      }
    }
  } else {
    center <- recipe$marker_center
    scale <- recipe$marker_scale
  }
  long$y <- (long$y - center[long$oc]) / scale[long$oc]
  subject_index <- match(long$subject_id, subject$subject_id)
  if (anyNA(subject_index)) stop("internal subject mapping failed.", call. = FALSE)
  long$fup_time <- subject$fup_time[subject_index]
  long$evt <- subject$evt[subject_index]
  if (have_outcome && any(long$time > long$fup_time + 1e-8)) {
    bad <- unique(long$subject_id[long$time > long$fup_time + 1e-8])
    stop("measurements occur after event/censoring time for ids: ",
         paste(utils::head(bad, 5L), collapse = ", "), ".", call. = FALSE)
  }
  if (length(baseline_names)) {
    long <- cbind(
      long,
      subject[subject_index, baseline_names, drop = FALSE]
    )
  }
  missing_subjects <- setdiff(subject$subject_id, unique(long$subject_id))
  if (length(missing_subjects)) {
    stop("subjects have no usable marker observations: ",
         paste(utils::head(missing_subjects, 5L), collapse = ", "), ".",
         call. = FALSE)
  }
  long$oc <- factor(long$oc, levels = markers)
  long <- long[order(long$subject_id, long$time, long$oc),
               c("subject_id", "time", "oc", "y", "fup_time", "evt",
                 baseline_names), drop = FALSE]
  long <- data.table::as.data.table(long)

  if (learning) {
    recipe <- structure(list(
      schema = 1L,
      mapping = mapping[names(mapping) != "baseline"],
      markers = markers,
      transform = transform,
      standardize = mapping$standardize,
      marker_center = center,
      marker_scale = scale,
      baseline_formula = formula,
      baseline_terms = baseline$terms,
      baseline_xlevels = baseline$xlevels,
      baseline_contrasts = baseline$contrasts,
      baseline_labels = baseline$labels,
      baseline_columns = baseline_names
    ), class = "sbjm_recipe")
  }
  structure(list(
    data = long, markers = markers, baseline = baseline_names,
    recipe = recipe, outcome_observed = have_outcome
  ), class = "sbjm_data")
}

#' Prepare longitudinal-survival data
#'
#' Converts wide or long biomarker data to the package's canonical long form.
#' Transformations and marker standardization are learned from this data and
#' stored in a serializable recipe. Marker standardization never changes the
#' event-time scale used by covariance trends.
#'
#' @param data A data frame with repeated biomarker measurements.
#' @param id,time,event_time,event Column names for subject id, measurement
#'   time, observed event/censoring time, and 0/1 event indicator.
#' @param markers Marker names. In wide format these are value columns; in long
#'   format `NULL` uses markers in first-appearance order.
#' @param baseline `NULL`, baseline column names, or a one-sided formula. Factor
#'   variables are expanded with a training-derived model-matrix recipe.
#'   Continuous baseline variables must already have training-subject mean zero
#'   and sample standard deviation one. Binary and factor variables are exempt.
#' @param format Either `"long"` or `"wide"`.
#' @param marker,value Long-format marker-name and marker-value columns.
#' @param transform Optional named transformations. Values may be
#'   `"identity"`, `"log"`, `"log1p"`, `"sqrt"`, or a list such as
#'   `list(name = "power", power = -4, scale = 0.1)`.
#' @param standardize Standardize each transformed marker using statistics from
#'   this data.
#' @param recipe An existing recipe returned by `sbjm_prepare()`. When supplied,
#'   all mappings, transforms, factor levels, centers, and scales are reused.
#'
#' @return An `sbjm_data` object.
#' @export
sbjm_prepare <- function(
    data, id = "subject_id", time = "time", event_time = "fup_time",
    event = "evt", markers = NULL, baseline = NULL,
    format = c("long", "wide"), marker = "oc", value = "y",
    transform = NULL, standardize = TRUE, recipe = NULL) {
  if (!is.null(recipe)) {
    return(.sbjm_prepare_impl(data, recipe = recipe, require_outcome = TRUE))
  }
  format <- match.arg(format)
  columns <- c(id = id, time = time, event_time = event_time, event = event,
               marker = marker, value = value)
  if (anyNA(columns) || any(!nzchar(columns))) {
    stop("column arguments must be nonempty strings.", call. = FALSE)
  }
  if (is.null(markers) && format == "long") {
    .sbjm_frontend_check_columns(data, marker, "data")
    markers <- unique(as.character(data[[marker]]))
    markers <- markers[!is.na(markers) & nzchar(markers)]
  }
  markers <- unique(as.character(markers))
  if (!length(markers) || anyNA(markers) || any(!nzchar(markers))) {
    stop("markers must identify at least one non-missing marker.",
         call. = FALSE)
  }
  if (!is.logical(standardize) || length(standardize) != 1L ||
      is.na(standardize)) {
    stop("standardize must be TRUE or FALSE.", call. = FALSE)
  }
  mapping <- list(
    id = id, time = time, event_time = event_time, event = event,
    markers = markers, baseline = .sbjm_baseline_formula(baseline),
    format = format, marker = marker, value = value,
    transform = .sbjm_transform_specs(transform, markers),
    standardize = standardize
  )
  .sbjm_prepare_impl(data, mapping = mapping, require_outcome = TRUE)
}

#' @export
print.sbjm_data <- function(x, ...) {
  cat("<sbjm_data>", length(unique(x$data$subject_id)), "subjects,",
      nrow(x$data), "observations,", length(x$markers), "markers\n")
  invisible(x)
}
