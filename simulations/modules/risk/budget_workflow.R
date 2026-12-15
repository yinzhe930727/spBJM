# Table 2 uses the original convergence criteria below plus the prediction
# and metric checks in prediction_workflow.R. The package flag and the stricter
# reciprocal condition number threshold of 2^-13 are recorded separately.
budget_sealed_qualified <- function(fit) {
  identical(fit$converged, TRUE) &&
    identical(fit$lambda_converged, TRUE) &&
    identical(fit$trend_boundary, FALSE) &&
    identical(fit$solve_eigen_fallback, FALSE) &&
    identical(fit$hfs_excessive_jitter, FALSE)
}

budget_preserved_diagnostics <- function(original) {
  force(original)
  function(model) {
    actual <- model$fit$qualified
    rcond <- model$fit$solve_min_rcond
    strict <- budget_sealed_qualified(model$fit) &&
      is.numeric(rcond) && length(rcond) == 1L && is.finite(rcond) && rcond >= 2^-13
    reporting_copy <- model
    reporting_copy$fit$qualified <- budget_sealed_qualified(model$fit)
    reporting_copy$fit$qualification_min_rcond <- NA_real_
    out <- original(reporting_copy)
    out$actual_package_qualified <- actual
    out$current_helper_qualified <- strict
    out$current_helper_min_rcond <- 2^-13
    out$qualification_policy <- "explicit archived reporting rule; current package flag retained separately"
    out
  }
}
