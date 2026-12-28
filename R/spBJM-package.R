#' spBJM: semiparametric backward joint models
#'
#' The package exposes one preparation function, one fitting function, the
#' standard [predict()] generic, one evaluation function, and a main-model-only
#' one-marker screening test. Numerical engine helpers remain internal.
#'
#' @examples
#' \dontrun{
#' training <- sbjm_prepare(
#'   longitudinal_train, id = "id", time = "visit",
#'   event_time = "follow_up", event = "event",
#'   marker = "marker", value = "value",
#'   markers = c("marker_a", "marker_b"), baseline = ~ age + treatment
#' )
#' model <- sbjm_fit(training, tau = 12, covariance_time = "log-linear")
#' risk <- predict(model, longitudinal_test, landmark = c(3, 6), horizon = 1:3)
#' sbjm_evaluate(risk)
#' }
#'
#' @keywords internal
#' @import data.table
#' @importFrom stats optim optimize plogis qlogis setNames weighted.mean
#' @importFrom utils head tail
#' @useDynLib spBJM, .registration = TRUE
#' @importFrom Rcpp evalCpp
"_PACKAGE"
