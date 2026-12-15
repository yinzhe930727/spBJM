## External baseline-covariate standardization required by splineBJM 0.1.2.
## The scientific DGP remains on raw x1/x2; only a copied API input is changed.

r63_baseline_variables <- c("x1", "x2")
r63_baseline_standardization_tolerance <- 1e-12

r63_validate_baseline_recipe <- function(recipe,
                                         variables = r63_baseline_variables) {
  valid <- is.list(recipe) && identical(recipe$schema, 1L) &&
    identical(recipe$variables, variables) &&
    identical(names(recipe$center), variables) &&
    identical(names(recipe$scale), variables) &&
    all(is.finite(recipe$center)) && all(is.finite(recipe$scale)) &&
    all(recipe$scale > 0) &&
    identical(recipe$center_definition, "training-subject mean") &&
    identical(recipe$scale_definition, "training-subject sample SD")
  if (!valid) stop("Invalid external baseline-standardization recipe")
  invisible(TRUE)
}

r63_standardize_baseline <- function(
    long, recipe = NULL, id = "subject_id",
    variables = r63_baseline_variables,
    tolerance = r63_baseline_standardization_tolerance) {
  if (!requireNamespace("data.table", quietly = TRUE)) {
    stop("data.table is required")
  }
  if (!is.data.frame(long)) stop("long must be a data frame")
  variables <- as.character(variables)
  required <- c(id, variables)
  missing <- setdiff(required, names(long))
  if (length(missing)) {
    stop("Missing baseline-standardization columns: ",
         paste(missing, collapse = ", "))
  }
  if (length(tolerance) != 1L || !is.finite(tolerance) || tolerance <= 0) {
    stop("tolerance must be one positive finite value")
  }

  data <- data.table::copy(data.table::as.data.table(long))
  id_value <- as.character(data[[id]])
  if (anyNA(id_value) || any(!nzchar(id_value))) {
    stop("subject ids must be complete and nonempty")
  }
  first <- !duplicated(id_value)
  subject_id <- id_value[first]
  subject_index <- match(id_value, subject_id)
  if (anyNA(subject_index)) stop("Internal subject mapping failed")

  subject <- data[first, c(id, variables), with = FALSE]
  for (variable in variables) {
    value <- data[[variable]]
    if (!is.numeric(value) || any(!is.finite(value))) {
      stop("Baseline covariate must be finite numeric: ", variable)
    }
    reference <- subject[[variable]][subject_index]
    if (any(value != reference)) {
      stop("Baseline covariate is not constant within subject: ", variable)
    }
  }

  learned <- is.null(recipe)
  raw_center <- stats::setNames(vapply(
    variables, function(variable) mean(subject[[variable]]), numeric(1)
  ), variables)
  raw_scale <- stats::setNames(vapply(
    variables, function(variable) stats::sd(subject[[variable]]), numeric(1)
  ), variables)
  if (learned) {
    if (any(!is.finite(raw_scale)) || any(raw_scale <= 0)) {
      stop("Cannot standardize a constant or undefined baseline covariate")
    }
    recipe <- structure(list(
      schema = 1L,
      variables = variables,
      center = raw_center,
      scale = raw_scale,
      center_definition = "training-subject mean",
      scale_definition = "training-subject sample SD",
      n_training_subjects = length(subject_id),
      event_time_transformed = FALSE
    ), class = "r63_baseline_recipe")
  } else {
    r63_validate_baseline_recipe(recipe, variables)
  }

  for (variable in variables) {
    data.table::set(
      data, j = variable,
      value = (data[[variable]] - recipe$center[[variable]]) /
        recipe$scale[[variable]]
    )
  }
  standardized_subject <- data[first, variables, with = FALSE]
  post_center <- stats::setNames(vapply(
    variables, function(variable) mean(standardized_subject[[variable]]),
    numeric(1)
  ), variables)
  post_scale <- stats::setNames(vapply(
    variables, function(variable) stats::sd(standardized_subject[[variable]]),
    numeric(1)
  ), variables)
  post_mean_error <- max(abs(post_center))
  post_sd_error <- max(abs(post_scale - 1))
  if (learned && (post_mean_error > tolerance || post_sd_error > tolerance)) {
    stop("External baseline standardization failed its training-data check")
  }
  if (learned) {
    recipe$training_post_center <- post_center
    recipe$training_post_scale <- post_scale
    recipe$training_post_mean_error <- post_mean_error
    recipe$training_post_sd_error <- post_sd_error
    recipe$tolerance <- tolerance
  }

  list(
    data = data,
    recipe = recipe,
    summary = list(
      learned = learned,
      n_subjects = length(subject_id),
      raw_center = raw_center,
      raw_scale = raw_scale,
      transformed_center = post_center,
      transformed_scale = post_scale,
      transformed_mean_error = post_mean_error,
      transformed_sd_error = post_sd_error,
      event_time_transformed = FALSE
    )
  )
}
