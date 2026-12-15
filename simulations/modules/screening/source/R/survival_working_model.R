.bjm_screen_chol_solve <- function(a, b) {
  r <- chol((a + t(a)) / 2)
  backsolve(r, forwardsolve(t(r), b))
}

bjm_screen_fit_survival <- function(subject, baseline) {
  if (!requireNamespace("survival", quietly = TRUE)) {
    stop("Package 'survival' is required for the full/CE analysis.",
         call. = FALSE)
  }
  if (!is.data.frame(subject)) {
    stop("subject must be a data.frame.", call. = FALSE)
  }
  if (!is.character(baseline) || anyNA(baseline)) {
    stop("baseline must be a character vector without NA.", call. = FALSE)
  }
  required <- c("fup_time", "evt", baseline)
  missing <- setdiff(required, names(subject))
  if (length(missing)) {
    stop("subject is missing: ", paste(missing, collapse = ", "),
         call. = FALSE)
  }
  formula <- if (length(baseline)) {
    stats::reformulate(baseline, response = "Surv(fup_time, evt)")
  } else {
    stats::as.formula("Surv(fup_time, evt) ~ 1")
  }
  formula_environment <- new.env(parent = environment(formula))
  formula_environment$Surv <- survival::Surv
  environment(formula) <- formula_environment
  survival::coxph(formula, data = subject, x = TRUE, ties = "breslow")
}
